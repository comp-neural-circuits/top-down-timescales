"""Phase-2-equivalent sliding intrinsic timescales for sessions excluded from the main
pipeline for having no single spontaneous epoch >= min_longest_block_s (400s), one session.

These 6 sessions (out of the 12 Sst+VISp candidates) were skipped by phase2_timescales.py
entirely: `sl.longest_spontaneous_block` only looks at the single longest epoch, and none of
theirs clears 400s. But they all have ~1200-1270s of TOTAL spontaneous time, spread across
15-16 epochs -- just fragmented, not absent. Checked directly: only 3 of those epochs per
session are individually >= window_s (120s) -- the same three durations in every one of these
6 sessions (~289s, ~301s, ~300s), separated by ~500s median gaps (other stimulus blocks in
between). Concatenating across those gaps would mix temporally-distant, behaviorally-unrelated
periods into fake "adjacent" windows, so this script instead runs the exact same sliding-window
tau-fit engine (sliding_timescale_locomotion.py, unmodified, the same one phase2_timescales.py
uses) independently on each of the >= window_s epochs, then pools the resulting windows -- no
window ever crosses a gap between epochs.

Mirrors phase2_timescales.py's E-unit selection exactly (broad-spiking, amplitude-cutoff QC,
optotagged SST excluded) and its output schema/filenames, so every downstream analysis built
around phase2_sliding_tau_sess_*.pkl / phase2_sliding_sst_sess_*.pkl works unchanged against
this folder's output -- just point RESULTS_DIR (or glob across both folders) at this directory
too. cre_units (SST tagging) are read from the existing pipeline's results dir, read-only --
optotagging has already been run for these sessions, no need to redo it.

Self-contained folder: local common.py / fit_utils.py / sliding_timescale_locomotion.py copies.

Requires (read-only): <cre_units_dir>/cre_units_factor{F}_sess_{sess_id}.pkl (--factor, default 3)

Output (new folder, --save_dir):
    phase2_sliding_tau_sess_{sess_id}.pkl   per-(unit, window) tau + mean_speed
    phase2_sliding_sst_sess_{sess_id}.pkl   per-(SST unit, window) rate

Run:
    python fragmented_phase2.py --sess_id 715093703 --save_dir <new>
"""
import argparse
import os
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PIPELINE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, PIPELINE_DIR)

import common
import sliding_timescale_locomotion as sl
from allensdk.brain_observatory.ecephys.ecephys_project_cache import EcephysProjectCache


def qualifying_spontaneous_epochs(session, min_epoch_s):
    """Every spontaneous epoch >= min_epoch_s, sorted by start time (not just the longest)."""
    epochs = session.get_stimulus_epochs()
    spont = epochs[epochs["stimulus_name"] == "spontaneous"].sort_values("start_time")
    long_enough = spont[(spont["stop_time"] - spont["start_time"]) >= min_epoch_s]
    return list(zip(long_enough["start_time"].to_numpy(), long_enough["stop_time"].to_numpy()))


def sst_window_rates(session, cre_units, windows, window_s):
    """Per-(SST unit, window) firing rate -- same recipe as phase2_timescales.py's
    sst_window_rates, minus the Phase-1 direction label (not needed here, not computed for
    these sessions).
    """
    half = window_s / 2.0
    centers = windows["window_center_s"].to_numpy()
    rows = []
    for uid in cre_units:
        uid = int(uid)
        st = np.sort(session.spike_times[uid])
        lo = np.searchsorted(st, centers - half, side="left")
        hi = np.searchsorted(st, centers + half, side="right")
        rate = (hi - lo) / window_s
        for j in range(len(centers)):
            rows.append({
                "sst_unit_id":     uid,
                "window_idx":      int(windows["window_idx"].iloc[j]),
                "window_center_s": float(centers[j]),
                "sst_rate_hz":     float(rate[j]),
            })
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(
        description="Phase-2-equivalent tau fits over fragmented spontaneous epochs, one session."
    )
    parser.add_argument("--sess_id", type=int, required=True)
    parser.add_argument("--config", type=str, default=os.path.join(PIPELINE_DIR, "config_fragmented.json"))
    parser.add_argument("--manifest", type=str, default=None)
    parser.add_argument("--cre_units_dir", type=str, default=None,
                        help="Existing folder holding cre_units_factor{F}_sess_*.pkl (read-only).")
    parser.add_argument("--factor", type=int, default=3,
                        help="Optotagging factor_evoked used to name the cre_units file (must match phase0's run).")
    parser.add_argument("--save_dir", type=str, required=True,
                        help="New output folder for this script's own results.")
    args = parser.parse_args()

    cfg      = common.load_config(args.config)
    manifest = args.manifest or cfg["paths"]["manifest"]
    save_dir = Path(args.save_dir)
    save_dir.mkdir(parents=True, exist_ok=True)
    sess_id  = args.sess_id

    p2       = cfg["phase2"]
    area     = p2["area"]
    bin_size = cfg["shared"]["spont_bin_s"]
    window_s = p2["window_s"]
    step_s   = p2["step_s"]
    min_epoch_s = cfg["min_epoch_s"]

    tau_f = save_dir / f"phase2_sliding_tau_sess_{sess_id}.pkl"
    sst_f = save_dir / f"phase2_sliding_sst_sess_{sess_id}.pkl"
    if tau_f.exists() and sst_f.exists():
        print(f"Skipping (exists): {tau_f.name}, {sst_f.name}")
        return

    cre_units_dir = Path(args.cre_units_dir or cfg["paths"]["cre_units_dir"])
    cre_f = cre_units_dir / f"cre_units_factor{args.factor}_sess_{sess_id}.pkl"
    if not cre_f.exists():
        print(f"ERROR: cre_units file missing: {cre_f}")
        sys.exit(1)
    with open(cre_f, "rb") as f:
        cre_units = pickle.load(f)
    cre_set = set(int(u) for u in cre_units)
    print(f"sess {sess_id}: {len(cre_units)} optotagged SST units (reused, not recomputed)")

    cache   = EcephysProjectCache.from_warehouse(manifest=manifest)
    session = cache.get_session_data(sess_id)

    epochs = qualifying_spontaneous_epochs(session, min_epoch_s)
    print(f"sess {sess_id}: {len(epochs)} spontaneous epochs >= {min_epoch_s}s: "
          f"{[(round(t0, 1), round(t1 - t0, 1)) for t0, t1 in epochs]}")
    if not epochs:
        pd.DataFrame().to_pickle(tau_f)
        pd.DataFrame().to_pickle(sst_f)
        print(f"sess {sess_id}: no qualifying epochs -> empty output")
        return

    t2p_exc_ms = cfg["shared"]["t2p_exc_ms"]
    units = session.units
    units = units[(units["ecephys_structure_acronym"] == area)
                  & (units["amplitude_cutoff"] <= p2["amp_cutoff"])
                  & (units["waveform_duration"].fillna(0) >= t2p_exc_ms)]
    unit_ids = [uid for uid in units.index.values if int(uid) not in cre_set]
    print(f"sess {sess_id}: {len(unit_ids)} {area} E units (amplitude_cutoff <= {p2['amp_cutoff']})")
    if len(unit_ids) == 0:
        pd.DataFrame().to_pickle(tau_f)
        pd.DataFrame().to_pickle(sst_f)
        return

    all_rows = []
    idx_offset = 0
    for ep_i, (t0, t1) in enumerate(epochs):
        counts, edges = sl.bin_units_in_window(session, unit_ids, t0, t1, bin_size)
        rows, n_windows = sl.compute_sliding_tau(
            args.sess_id, unit_ids, counts, edges, session.running_speed,
            bin_size, window_s, step_s=step_s, maxlag_s=p2["maxlag_s"], min_rate_hz=p2["min_rate_hz"],
        )
        for r in rows:
            r["window_idx"] += idx_offset
            r["epoch_idx"] = ep_i
        all_rows.extend(rows)
        idx_offset += n_windows
        print(f"  epoch {ep_i} [{t0:.1f},{t1:.1f}] ({t1 - t0:.1f}s): {n_windows} windows, "
              f"{len(rows)} (unit,window) tau rows")

    tau_df = pd.DataFrame(all_rows)
    if not tau_df.empty:
        tau_df["session_id"] = sess_id

    if tau_df.empty:
        sst_df = pd.DataFrame()
    else:
        windows = (tau_df[["window_idx", "window_center_s"]]
                  .drop_duplicates().sort_values("window_idx").reset_index(drop=True))
        sst_df = sst_window_rates(session, cre_units, windows, window_s)
        if not sst_df.empty:
            sst_df["session_id"] = sess_id

    tau_df.to_pickle(tau_f)
    sst_df.to_pickle(sst_f)
    print(f"sess {sess_id}: {len(tau_df)} total (unit,window) tau rows -> {tau_f.name}")
    print(f"sess {sess_id}: {len(sst_df)} total (SST unit,window) rows -> {sst_f.name}")


if __name__ == "__main__":
    main()
