"""Per-window mean effective pupil diameter, for one session -- reads window centers
straight from the existing phase2_sliding_tau_sess_{sess_id}.pkl (main or fragmented
pipeline, whichever exists), so the output aligns exactly with tau_pc's own windows.

pupil_on_windows() computes the effective diameter as 2*sqrt(width*height), with
NaN/blink samples dropped before averaging -- implemented here directly to keep this
folder self-contained.

Output (new folder, --save_dir): pupil_by_window_sess_{sess_id}.pkl
    columns: session_id, window_center_s, pupil (float, NaN where no eye-tracking data
    falls in that window)

Run:
    python fetch_pupil.py --sess_id 794812542 --tau_dir <existing> --save_dir <new>
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from allensdk.brain_observatory.ecephys.ecephys_project_cache import EcephysProjectCache


def pupil_on_windows(session, window_centers, window_s):
    pup = session.get_pupil_data()
    if pup is None or len(pup) == 0:
        return None
    times = pup.index.to_numpy(dtype=float)
    diam = 2.0 * np.sqrt(pup["pupil_width"].to_numpy(dtype=float)
                         * pup["pupil_height"].to_numpy(dtype=float))
    keep = np.isfinite(times) & np.isfinite(diam)
    times, diam = times[keep], diam[keep]
    if len(times) < 2:
        return None

    out = np.full(len(window_centers), np.nan)
    half = window_s / 2.0
    for i, wc in enumerate(window_centers):
        mask = (times >= wc - half) & (times < wc + half)
        if mask.any():
            out[i] = float(diam[mask].mean())
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sess_id", type=int, required=True)
    parser.add_argument("--manifest", type=str, required=True)
    parser.add_argument("--tau_dir", type=str, required=True,
                        help="Existing folder holding phase2_sliding_tau_sess_{sess_id}.pkl (read-only).")
    parser.add_argument("--window_s", type=float, default=120.0,
                        help="Window duration used by that tau file (for the half-width around each center).")
    parser.add_argument("--save_dir", type=str, required=True)
    args = parser.parse_args()

    save_dir = Path(args.save_dir)
    save_dir.mkdir(parents=True, exist_ok=True)
    sess_id = args.sess_id

    out_f = save_dir / f"pupil_by_window_sess_{sess_id}.pkl"
    if out_f.exists():
        print(f"Skipping (exists): {out_f.name}")
        return

    tau_f = Path(args.tau_dir) / f"phase2_sliding_tau_sess_{sess_id}.pkl"
    if not tau_f.exists():
        print(f"ERROR: tau file missing: {tau_f}")
        sys.exit(1)
    tau_df = pd.read_pickle(tau_f)
    window_centers = np.sort(tau_df["window_center_s"].unique())
    print(f"sess {sess_id}: {len(window_centers)} unique windows from {tau_f.name}")

    cache = EcephysProjectCache.from_warehouse(manifest=args.manifest)
    session = cache.get_session_data(sess_id)

    pupil_vals = pupil_on_windows(session, window_centers, args.window_s)
    if pupil_vals is None:
        print(f"sess {sess_id}: no eye-tracking data -> empty output")
        pd.DataFrame(columns=["session_id", "window_center_s", "pupil"]).to_pickle(out_f)
        return

    df = pd.DataFrame({"session_id": sess_id, "window_center_s": window_centers, "pupil": pupil_vals})
    n_valid = df["pupil"].notna().sum()
    df.to_pickle(out_f)
    print(f"sess {sess_id}: {n_valid}/{len(df)} windows with valid pupil -> {out_f.name}")


if __name__ == "__main__":
    main()
