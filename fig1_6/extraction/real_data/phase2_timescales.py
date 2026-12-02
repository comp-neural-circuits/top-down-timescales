"""Phase 2 — Sliding intrinsic timescales: one session.

For the single longest spontaneous block, slides a window over bin_size-binned
VISp units and fits one intrinsic timescale (classical autocorrelation +
exponential) per (unit, window) — the exact engine in
``sliding_timescale_locomotion.py``. Each window carries the running-speed
regressor; a companion table carries each tagged SST cell's per-window firing
rate, optionally alongside its Phase 1 direction label if that file is present.

Phase 1 output (phase1_sstdir_sess_{sess_id}.pkl) is read if present but not
required -- if missing, every SST unit is labeled "unlabeled" and the rest of the
pipeline runs unchanged (matches fragmented_phase2.py, which never computes Phase 1
at all: "not needed here"). The fig1_6 analysis notebook doesn't use the direction column
downstream (sst_pc there selects it out), so Phase 1 isn't included in this folder.

Outputs (both in save_dir):
    phase2_sliding_tau_sess_{sess_id}.pkl   per-(unit, window) tau + mean_speed
    phase2_sliding_sst_sess_{sess_id}.pkl   per-(SST unit, window) rate + direction

Run (directly, once per session index):
    python phase2_timescales.py --session_idx 0
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PIPELINE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, PIPELINE_DIR)

import common
import sliding_timescale_locomotion as sl


def sst_window_rates(session, cre_units, windows, window_s, direction_by_uid):
    """Per-(SST unit, window) firing rate + Phase 1 direction label.

    windows : DataFrame with unique columns (window_idx, window_center_s).
    rate = (# spikes in [c - window_s/2, c + window_s/2]) / window_s, via
    searchsorted on the sorted spike times (matches sliding_timescale_sst).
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
        direction = direction_by_uid.get(uid, "unlabeled")
        for j in range(len(centers)):
            rows.append({
                "sst_unit_id":     uid,
                "window_idx":      int(windows["window_idx"].iloc[j]),
                "window_center_s": float(centers[j]),
                "sst_rate_hz":     float(rate[j]),
                "direction":       direction,
            })
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(
        description="Phase 2: sliding intrinsic timescale fits, one session."
    )
    parser.add_argument("--session_idx", type=int, required=True)
    parser.add_argument("--config",   type=str,
                        default=os.path.join(PIPELINE_DIR, "config.json"))
    parser.add_argument("--manifest", type=str, default=None)
    parser.add_argument("--save_dir", type=str, default=None)
    parser.add_argument("--bin_size", type=float, default=None,
                        help="Override shared.spont_bin_s (the bin shared with phase 1).")
    parser.add_argument("--window_s", type=float, default=None,
                        help="Override phase2.window_s from config.")
    parser.add_argument("--step_s", type=float, default=None,
                        help="Override phase2.step_s (the slide between windows).")
    parser.add_argument("--area", type=str, default=None,
                        help="Override phase2.area from config (e.g. VISl, VISal, VISrl, VISam, "
                             "VISpm). Output filenames get an _<area> suffix when this differs "
                             "from the config's own phase2.area, so runs for other areas never "
                             "collide with the default-area (e.g. VISp) results.")
    args = parser.parse_args()

    cfg      = common.load_config(args.config)
    manifest = args.manifest or cfg["paths"]["manifest"]
    save_dir = Path(args.save_dir or cfg["paths"]["results_dir"])
    save_dir.mkdir(parents=True, exist_ok=True)

    p2       = cfg["phase2"]
    area     = args.area if args.area is not None else p2["area"]
    # bin_size is shared with phase 1 (the bout-detection bin) so both phases bin alike.
    bin_size = args.bin_size if args.bin_size is not None else cfg["shared"]["spont_bin_s"]
    window_s = args.window_s if args.window_s is not None else p2["window_s"]
    step_s   = args.step_s   if args.step_s   is not None else p2["step_s"]
    min_block_s = cfg["shared"]["min_longest_block_s"]

    sess_id, session, cre_units = common.setup_session(
        cfg, args.session_idx, save_dir, manifest
    )

    area_suffix = "" if area == p2["area"] else f"_{area}"
    tau_f = save_dir / f"phase2_sliding_tau{area_suffix}_sess_{sess_id}.pkl"
    sst_f = save_dir / f"phase2_sliding_sst{area_suffix}_sess_{sess_id}.pkl"
    if tau_f.exists() and sst_f.exists():
        print(f"Skipping (exists): {tau_f.name}, {sst_f.name}")
        return

    # Phase 1 SST direction labels (one row per labeled SST unit) -- optional; every
    # unit falls back to "unlabeled" if Phase 1 hasn't been run (see module docstring).
    dir_f = save_dir / f"phase1_sstdir_sess_{sess_id}.pkl"
    direction_by_uid = {}
    if dir_f.exists():
        df_sst_dir = pd.read_pickle(dir_f)
        if not df_sst_dir.empty:
            direction_by_uid = dict(
                zip(df_sst_dir["sst_unit_id"].astype(int), df_sst_dir["direction"])
            )
    else:
        print(f"Phase 1 sstdir pkl not found ({dir_f}) -- proceeding with all SST units 'unlabeled'.")

    # Longest spontaneous block + 30 s safeguard (same as phase 1).
    block = sl.longest_spontaneous_block(session)
    if block is None:
        print(f"Session {args.session_idx} (id {sess_id}): no spontaneous epoch; skipping.")
        return
    t0, t1 = block
    block_dur = t1 - t0
    print(f"  longest spontaneous block = {block_dur:.1f}s  [{t0:.1f}, {t1:.1f}]")
    if block_dur < min_block_s:
        print(f"  below min_longest_block_s ({min_block_s}s); skipping.")
        return

    # Broad-spiking E units (in `area`) passing the amplitude-cutoff QC, optotagged SST excluded
    # (tau is fit only for the putative-E population that phase 3 decodes).
    t2p_exc_ms = cfg["shared"]["t2p_exc_ms"]
    cre_set    = set(int(u) for u in cre_units)
    units = session.units
    units = units[(units["ecephys_structure_acronym"] == area)
                  & (units["amplitude_cutoff"] <= p2["amp_cutoff"])
                  & (units["waveform_duration"].fillna(0) >= t2p_exc_ms)]   # waveform_duration is in ms
    unit_ids = [uid for uid in units.index.values if int(uid) not in cre_set]
    print(f"  {len(unit_ids)} {area} units (amplitude_cutoff <= {p2['amp_cutoff']})")
    if len(unit_ids) == 0:
        return

    counts, edges = sl.bin_units_in_window(session, unit_ids, t0, t1, bin_size)
    rows, n_windows = sl.compute_sliding_tau(
        args.session_idx, unit_ids, counts, edges, session.running_speed,
        bin_size, window_s,
        step_s=step_s, maxlag_s=p2["maxlag_s"], min_rate_hz=p2["min_rate_hz"],
    )
    tau_df = pd.DataFrame(rows)
    if not tau_df.empty:
        tau_df["session_id"] = sess_id

    # SST regressor on the windows that produced tau fits.
    if tau_df.empty:
        sst_df = pd.DataFrame()
    else:
        windows = (tau_df[["window_idx", "window_center_s"]]
                   .drop_duplicates()
                   .sort_values("window_idx")
                   .reset_index(drop=True))
        sst_df = sst_window_rates(session, cre_units, windows, window_s, direction_by_uid)
        if not sst_df.empty:
            sst_df["session_id"] = sess_id

    tau_df.to_pickle(tau_f)
    sst_df.to_pickle(sst_f)
    print(f"  {n_windows} windows, {len(tau_df)} (unit, window) tau rows -> {tau_f.name}")
    print(f"  {len(sst_df)} (SST unit, window) rows -> {sst_f.name}")
    if not sst_df.empty:
        print(f"  SST directions: {sst_df.groupby('sst_unit_id')['direction'].first().value_counts().to_dict()}")


if __name__ == "__main__":
    main()
