"""Shared helpers for the SST modulation pipeline.

This folder is self-contained: the only tau-fit helpers it needs (comp_cc,
exp_decay, process_condition) are copied into local fit_utils.py.
"""
import json
import os
import pickle
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from scipy.ndimage import gaussian_filter1d, label

from allensdk.brain_observatory.ecephys.ecephys_project_cache import EcephysProjectCache


# ---------------------------------------------------------------------------
# Config helpers
# ---------------------------------------------------------------------------

# Strip `//` line comments that live outside of strings (config.json documents
# its choices with JSON5-style `//` comments, which strict json.load rejects).
_JSON_COMMENT = re.compile(r'("(?:\\.|[^"\\])*")|//[^\n]*')


def load_config(config_path):
    """Load config dict from a JSON file, tolerating `//` line comments."""
    with open(config_path) as f:
        text = f.read()
    text = _JSON_COMMENT.sub(lambda m: m.group(1) if m.group(1) else "", text)
    return json.loads(text)


def bins(seconds, cfg):
    """Convert a duration in seconds to an integer bin count via spont_bin_s."""
    return int(round(seconds / cfg["shared"]["spont_bin_s"]))


def bouts_kwargs_from_config(cfg):
    """Return keyword arguments for analyze_sst_bouts_in_session derived from config."""
    s = cfg["shared"]
    return dict(
        bin_s              = s["spont_bin_s"],
        sigma_s            = s["sigma_s"],
        threshold_k        = s["threshold_k"],
        min_bout_bins      = bins(s["min_bout_dur_s"],     cfg),
        min_active_bins    = bins(s["min_active_dur_s"],   cfg),
        min_baseline_bins  = bins(s["min_baseline_dur_s"], cfg),
        min_spont_dur_s    = s["min_spont_dur_s"],
        use_longest_block  = s["use_longest_spont_block"],
        min_longest_block_s = s["min_longest_block_s"],
        area               = cfg["phase2"]["area"],
        t2p_exc_ms         = s["t2p_exc_ms"],
    )


# ---------------------------------------------------------------------------
# Session setup
# ---------------------------------------------------------------------------

def get_session_ids(cache, cfg):
    """Return list of Sst/VISp session IDs in canonical order.

    Reproduces the cell-3 filter from the original notebook: genotype-prefix
    match + has_any of required_structures. Order follows sessions.index.
    """
    genotype_prefix = cfg["session_selection"]["genotype_prefix"]
    required        = set(cfg["session_selection"]["required_structures"])
    sessions        = cache.get_session_table()
    sst_sessions    = sessions[sessions.full_genotype.str.match(genotype_prefix)]

    def has_any(arr):
        if isinstance(arr, np.ndarray):
            arr = arr.tolist()
        if arr and isinstance(arr[0], (list, np.ndarray)):
            arr = arr[0]
        return bool(set(arr) & required)

    mask = sst_sessions["ecephys_structure_acronyms"].map(has_any)
    return sst_sessions.index[mask].tolist()


def optotag_session(session, cfg):
    """Compute optotagged SST unit IDs for one session (FACTOR_EVOKED criterion).

    Returns np.ndarray of unit IDs.  Uses the parameters from cfg["optotagging"].
    """
    ot         = cfg["optotagging"]
    factor     = ot["factor_evoked"]
    time_res   = ot["time_resolution"]
    bin_edges  = np.arange(ot["bin_edges_start"], ot["bin_edges_stop"], time_res)
    bl_start, bl_stop = ot["baseline_start"], ot["baseline_stop"]
    ev_start, ev_stop = ot["evoked_start"],   ot["evoked_stop"]

    trials = session.optogenetic_stimulation_epochs[
        (session.optogenetic_stimulation_epochs.duration > ot["trial_duration_min"]) &
        (session.optogenetic_stimulation_epochs.duration < ot["trial_duration_max"])
    ]
    units = session.units[
        session.units.ecephys_structure_acronym.str.match(ot.get("structure_prefix", "VIS"))
    ]

    spike_matrix = np.zeros((len(trials), len(bin_edges), len(units)))
    for unit_idx, unit_id in enumerate(units.index.values):
        spike_times = session.spike_times[unit_id]
        for trial_idx, trial_start in enumerate(trials.start_time.values):
            in_range = (
                (spike_times > trial_start + bin_edges[0]) &
                (spike_times < trial_start + bin_edges[-1])
            )
            binned = ((spike_times[in_range] - (trial_start + bin_edges[0])) / time_res).astype(int)
            spike_matrix[trial_idx, binned, unit_idx] = 1

    da = xr.DataArray(
        name="spike_counts",
        data=spike_matrix,
        coords={
            "trial_id":                          trials.index.values,
            "time_relative_to_stimulus_onset":   bin_edges,
            "unit_id":                           units.index.values,
        },
        dims=["trial_id", "time_relative_to_stimulus_onset", "unit_id"],
    )

    baseline = da.sel(time_relative_to_stimulus_onset=slice(bl_start, bl_stop))
    evoked   = da.sel(time_relative_to_stimulus_onset=slice(ev_start, ev_stop))

    baseline_rate = (
        baseline.sum(dim="time_relative_to_stimulus_onset").mean(dim="trial_id")
        / (baseline.sizes["time_relative_to_stimulus_onset"] * time_res)
    )
    evoked_rate = (
        evoked.sum(dim="time_relative_to_stimulus_onset").mean(dim="trial_id")
        / (evoked.sizes["time_relative_to_stimulus_onset"] * time_res)
    )

    mean_ratio_ok = (evoked_rate / (baseline_rate + 1)) > factor
    return da.unit_id[mean_ratio_ok].values


def get_cre_units(sess_id, cfg, save_dir, session=None):
    """Load pre-saved cre-unit file; compute and save if absent.

    File: {save_dir}/cre_units_factor{F}_sess_{sess_id}.pkl
    If the file is absent and session is None, raises FileNotFoundError.
    """
    factor = cfg["optotagging"]["factor_evoked"]
    fname  = Path(save_dir) / f"cre_units_factor{factor}_sess_{sess_id}.pkl"
    if fname.exists():
        with open(fname, "rb") as f:
            return pickle.load(f)
    if session is None:
        raise FileNotFoundError(
            f"Cre-unit file not found: {fname}\n"
            "Run phase0_optotagging.py first, or pass the session object."
        )
    cre_units = optotag_session(session, cfg)
    with open(fname, "wb") as f:
        pickle.dump(cre_units, f)
    print(f"  optotagging computed: {len(cre_units)} units → {fname.name}")
    return cre_units


def setup_session(cfg, session_idx, save_dir, manifest=None):
    """Build cache, resolve session_idx → sess_id, load session and cre units.

    Returns (sess_id, session, cre_units).
    """
    manifest_path = manifest or cfg["paths"]["manifest"]
    cache         = EcephysProjectCache.from_warehouse(manifest=manifest_path)
    session_ids   = get_session_ids(cache, cfg)

    if session_idx >= len(session_ids):
        print(f"session_idx {session_idx} out of range ({len(session_ids)} sessions)")
        sys.exit(0)

    sess_id = session_ids[session_idx]
    print(f"Session {session_idx}: Allen ID {sess_id}")
    session   = cache.get_session_data(sess_id)
    cre_units = get_cre_units(sess_id, cfg, save_dir, session=session)
    print(f"  {len(cre_units)} optotagged SST units")
    return sess_id, session, cre_units


# ---------------------------------------------------------------------------
# Phase-1 engine — bout detection and E-unit modulation
# ---------------------------------------------------------------------------

def analyze_sst_bouts_in_session(
    session, tagged_ids, bin_s=0.005, sigma_s=0.05, min_spont_dur_s=60.0,
    threshold_k=1.0, min_bout_bins=2, min_active_bins=10, min_baseline_bins=20,
    use_longest_block=False, min_longest_block_s=30.0, area="VISp", t2p_exc_ms=0.35
):
    """Single-session spontaneous bout detection and E-unit FR analysis.

    If ``use_longest_block`` is True, only the single longest consecutive
    spontaneous epoch is used (the session is skipped — empty returns — if that
    block is shorter than ``min_longest_block_s``). Otherwise all spontaneous
    epochs >= 5 s are concatenated and gated on ``min_spont_dur_s`` total.

    Returns
    -------
    pairwise_df, summary_df, activity, time, masks_by_tagged, activity_raw
    masks_by_tagged : {tagged_uid: {"mask_high","mask_low","bouts_high","bouts_low"}}
    """
    # 1. IDENTIFY UNITS  (restrict to `area` so the SST-direction "other" pool
    #    matches the VISp population used downstream in phases 2 and 3)
    units_area = session.units[session.units["ecephys_structure_acronym"] == area]
    all_uids   = units_area.index.to_numpy()
    tagged_ids = np.intersect1d(tagged_ids, all_uids)
    # "other" (putative E) pool = broad-spiking only; drops narrow-spiking FS/PV
    # interneurons so "E" matches the phase-3 decode population.
    dur_ms     = units_area["waveform_duration"].fillna(0)   # Allen waveform_duration is already in ms
    broad_ids  = units_area.index[dur_ms >= t2p_exc_ms].to_numpy()
    other_ids  = np.setdiff1d(broad_ids, tagged_ids)
    used_uids  = np.union1d(tagged_ids, other_ids)

    # 2. EXTRACT SPONTANEOUS INTERVALS (>= 5 s)
    stim = session.stimulus_presentations.dropna(subset=["start_time", "stop_time"])
    is_spont     = stim["stimulus_name"].astype(str).str.contains("spontaneous", case=False, na=False)
    valid_epochs = stim[is_spont & ((stim["stop_time"] - stim["start_time"]) >= 5.0)]

    if use_longest_block:
        # Single longest consecutive spontaneous block; skip if it is too short.
        if valid_epochs.empty:
            return pd.DataFrame(), pd.DataFrame(), {}, np.array([]), {}, {}
        durations = valid_epochs["stop_time"] - valid_epochs["start_time"]
        longest   = valid_epochs.loc[durations.idxmax()]
        if (longest["stop_time"] - longest["start_time"]) < min_longest_block_s:
            return pd.DataFrame(), pd.DataFrame(), {}, np.array([]), {}, {}
        intervals = [(longest["start_time"], longest["stop_time"])]
    else:
        intervals = list(zip(valid_epochs["start_time"], valid_epochs["stop_time"]))
        if not intervals or sum(t1 - t0 for t0, t1 in intervals) < min_spont_dur_s:
            return pd.DataFrame(), pd.DataFrame(), {}, np.array([]), {}, {}

    # 3. BUILD ACTIVITY MATRIX
    time_blocks       = []
    activity_dict     = {uid: [] for uid in used_uids}
    activity_raw_dict = {uid: [] for uid in used_uids}

    for t0, t1 in intervals:
        edges = np.arange(t0, t1 + bin_s, bin_s)
        if len(edges) < 2:
            continue
        time_blocks.append(edges[:-1] + bin_s / 2)
        for uid in used_uids:
            st     = session.spike_times[uid]
            counts, _ = np.histogram(st[(st >= t0) & (st < t1)], bins=edges)
            rate   = counts / bin_s
            activity_raw_dict[uid].append(rate)
            activity_dict[uid].append(
                gaussian_filter1d(rate, sigma=sigma_s / bin_s) if sigma_s > 0 else rate
            )

    time = np.concatenate(time_blocks) if time_blocks else np.array([])
    if len(time) == 0:
        return pd.DataFrame(), pd.DataFrame(), {}, np.array([]), {}, {}

    activity     = {uid: np.concatenate(activity_dict[uid])     for uid in used_uids}
    activity_raw = {uid: np.concatenate(activity_raw_dict[uid]) for uid in used_uids}
    other_traces = np.array([activity[uid] for uid in other_ids])

    # 4. DETECT BOUTS AND CALCULATE EFFECTS
    pairwise_rows, summary_rows = [], []
    masks_by_tagged = {}

    for tagged_uid in tagged_ids:
        trace = activity[tagged_uid]
        mu, sd = np.nanmean(trace), np.nanstd(trace)
        threshold_high = mu + threshold_k * sd
        threshold_low  = mu

        # above-average bouts (high state)
        labeled_high, n_high = label(trace > threshold_high)
        mask_high  = np.zeros_like(trace, dtype=bool)
        bouts_high = []
        for i in range(1, n_high + 1):
            idx = np.where(labeled_high == i)[0]
            if len(idx) >= min_bout_bins:
                mask_high[idx] = True
                bouts_high.append((idx[0], idx[-1] + 1))

        # below-average bouts (low state)
        labeled_low, n_low = label(trace <= threshold_low)
        mask_low  = np.zeros_like(trace, dtype=bool)
        bouts_low = []
        for i in range(1, n_low + 1):
            idx = np.where(labeled_low == i)[0]
            if len(idx) >= min_baseline_bins:
                mask_low[idx] = True
                bouts_low.append((idx[0], idx[-1] + 1))

        n_active, n_baseline = mask_high.sum(), mask_low.sum()
        if n_active < min_active_bins or n_baseline < min_baseline_bins:
            continue

        masks_by_tagged[tagged_uid] = {
            "mask_high":  mask_high,
            "mask_low":   mask_low,
            "bouts_high": bouts_high,
            "bouts_low":  bouts_low,
        }

        mean_active   = other_traces[:, mask_high].mean(axis=1)
        mean_baseline = other_traces[:, mask_low].mean(axis=1)
        deltas = mean_active - mean_baseline
        ratios = np.divide(
            mean_active, mean_baseline,
            out=np.full_like(mean_active, np.nan), where=mean_baseline != 0,
        )

        for i, other_uid in enumerate(other_ids):
            pairwise_rows.append({
                "tagged_unit_id":                   tagged_uid,
                "other_unit_id":                    other_uid,
                "mean_other_active":                mean_active[i],
                "mean_other_baseline":              mean_baseline[i],
                "delta_other_active_minus_baseline": deltas[i],
                "ratio_other_active_over_baseline":  ratios[i],
                "sign_other_effect": (
                    "positive" if deltas[i] > 0 else
                    "negative" if deltas[i] < 0 else "zero"
                ),
            })

        pop_active, pop_baseline = mean_active.mean(), mean_baseline.mean()
        summary_rows.append({
            "tagged_unit_id":                  tagged_uid,
            "mean_sst":                        mu,
            "std_sst":                         sd,
            "threshold_sst_high":              threshold_high,
            "threshold_sst_low":               threshold_low,
            "n_active_bins":                   n_active,
            "n_baseline_bins":                 n_baseline,
            "n_bouts_high":                    len(bouts_high),
            "n_bouts_low":                     len(bouts_low),
            "mean_bout_duration_s_high":       (np.mean([e - s for s, e in bouts_high]) * bin_s
                                                 if bouts_high else np.nan),
            "mean_bout_duration_s_low":        (np.mean([e - s for s, e in bouts_low]) * bin_s
                                                 if bouts_low else np.nan),
            "mean_pop_active":                 pop_active,
            "mean_pop_baseline":               pop_baseline,
            "delta_pop_active_minus_baseline": pop_active - pop_baseline,
            "ratio_pop_active_over_baseline":  pop_active / pop_baseline if pop_baseline != 0 else np.nan,
            "mean_other_delta":                deltas.mean(),
            "median_other_delta":              np.median(deltas),
            "frac_other_positive":             (deltas > 0).mean(),
            "frac_other_negative":             (deltas < 0).mean(),
            "n_other_units":                   len(other_ids),
        })

    pairwise_df = pd.DataFrame(pairwise_rows)
    if summary_rows:
        summary_df = (
            pd.DataFrame(summary_rows)
            .sort_values("delta_pop_active_minus_baseline", ascending=False)
            .reset_index(drop=True)
        )
    else:
        summary_df = pd.DataFrame()

    return pairwise_df, summary_df, activity, time, masks_by_tagged, activity_raw


def direction_labels_from_summary(summary_df, sst_delta_floor_hz):
    """Assign positive / negative / undetermined direction to each SST unit.

    Expects summary_df columns: tagged_unit_id, session_id, median_other_delta,
    frac_other_positive, frac_other_negative, n_other_units.
    Returns df_sst_dir DataFrame.
    """
    if summary_df.empty:
        return pd.DataFrame()

    rows = []
    for _, row in summary_df.iterrows():
        d = float(row["median_other_delta"])
        if d > sst_delta_floor_hz:
            direction = "positive"
        elif d < -sst_delta_floor_hz:
            direction = "negative"
        else:
            direction = "undetermined"
        rows.append({
            "session_id":          int(row["session_id"]),
            "sst_unit_id":         int(row["tagged_unit_id"]),
            "n_other_units":       int(row.get("n_other_units", 0)),
            "median_other_delta":  d,
            "frac_other_positive": float(row.get("frac_other_positive", np.nan)),
            "frac_other_negative": float(row.get("frac_other_negative", np.nan)),
            "direction":           direction,
        })
    return pd.DataFrame(rows)
