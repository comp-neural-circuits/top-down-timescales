"""Refined per-window pupil diameter: blink-interpolated, and blink-interpolated +
tonic-filtered, alongside the original raw version -- all three computed from the
same live-fetched sample-level trace so they're directly comparable.

Blink interpolation: blinks produce fast, large transients in the raw diameter trace
(the eyelid partially occludes the pupil during the constriction/dilation of a blink,
which the ellipse fit picks up as a genuine-looking but artifactual size change --
distinct from Allen's own NaN flags, which only mark full occlusion). Detected via the
diameter's time-derivative exceeding a robust (MAD-based) threshold, padded by
`--pad_s` seconds on each side, and linearly interpolated through.

Tonic filtering: a Gaussian low-pass (sigma = `--tonic_sigma_s` seconds) applied to the
blink-interpolated trace, isolating the slow (tonic) arousal component from fast
(phasic) transients -- same distinction as McGinley et al. 2015. Window-averaging alone
(the original method) approximates this crudely; an explicit filter is more robust to a
single large artifact sitting inside an otherwise-long window.

Output (new folder, --save_dir): pupil_by_window_refined_sess_{sess_id}.pkl
    columns: session_id, window_center_s, pupil_raw, pupil_blink_interp, pupil_tonic
    plus a printed summary of how many samples were flagged as blink-affected.

Run:
    python fetch_pupil_refined.py --sess_id 794812542 --tau_dir <existing> --save_dir <new>
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

from allensdk.brain_observatory.ecephys.ecephys_project_cache import EcephysProjectCache


def blink_interpolate(times, diam, mad_thresh, pad_s):
    """Linear-interpolate through fast-transient (blink) samples in a diameter trace."""
    dt = np.diff(times)
    deriv = np.diff(diam) / dt
    med = np.median(deriv)
    mad = np.median(np.abs(deriv - med))
    thresh = mad_thresh * 1.4826 * mad  # 1.4826 * MAD ~= SD for normally-distributed data

    bad = np.zeros(len(times), dtype=bool)
    flagged = np.where(np.abs(deriv - med) > thresh)[0]
    bad[flagged] = True
    bad[flagged + 1] = True

    if bad.any():
        for t in times[bad]:
            bad |= (times >= t - pad_s) & (times <= t + pad_s)

    diam_clean = diam.copy()
    n_good = (~bad).sum()
    if bad.any() and n_good >= 2:
        diam_clean[bad] = np.interp(times[bad], times[~bad], diam[~bad])
    return diam_clean, bad


def tonic_filter(times, diam, sigma_s):
    """Gaussian low-pass on a (near-uniformly-sampled) trace, sigma in seconds."""
    median_dt = np.median(np.diff(times))
    sigma_samples = sigma_s / median_dt
    return gaussian_filter1d(diam, sigma=sigma_samples, mode="nearest")


def window_means(times, diam, window_centers, window_s):
    half = window_s / 2.0
    out = np.full(len(window_centers), np.nan)
    for i, wc in enumerate(window_centers):
        mask = (times >= wc - half) & (times < wc + half)
        if mask.any():
            out[i] = float(diam[mask].mean())
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sess_id", type=int, required=True)
    parser.add_argument("--manifest", type=str, required=True)
    parser.add_argument("--tau_dir", type=str, required=True)
    parser.add_argument("--window_s", type=float, default=120.0)
    parser.add_argument("--mad_thresh", type=float, default=8.0,
                        help="Blink-detection threshold, in robust SDs (1.4826*MAD) of the diameter derivative.")
    parser.add_argument("--pad_s", type=float, default=0.1)
    parser.add_argument("--tonic_sigma_s", type=float, default=2.0)
    parser.add_argument("--save_dir", type=str, required=True)
    args = parser.parse_args()

    save_dir = Path(args.save_dir)
    save_dir.mkdir(parents=True, exist_ok=True)
    sess_id = args.sess_id

    out_f = save_dir / f"pupil_by_window_refined_sess_{sess_id}.pkl"
    if out_f.exists():
        print(f"Skipping (exists): {out_f.name}")
        return

    tau_f = Path(args.tau_dir) / f"phase2_sliding_tau_sess_{sess_id}.pkl"
    if not tau_f.exists():
        print(f"ERROR: tau file missing: {tau_f}")
        sys.exit(1)
    window_centers = np.sort(pd.read_pickle(tau_f)["window_center_s"].unique())

    cache = EcephysProjectCache.from_warehouse(manifest=args.manifest)
    session = cache.get_session_data(sess_id)

    pup = session.get_pupil_data()
    if pup is None or len(pup) == 0:
        print(f"sess {sess_id}: no eye-tracking data -> empty output")
        pd.DataFrame(columns=["session_id", "window_center_s", "pupil_raw",
                              "pupil_blink_interp", "pupil_tonic"]).to_pickle(out_f)
        return

    times = pup.index.to_numpy(dtype=float)
    diam = 2.0 * np.sqrt(pup["pupil_width"].to_numpy(dtype=float) * pup["pupil_height"].to_numpy(dtype=float))
    keep = np.isfinite(times) & np.isfinite(diam)
    times, diam = times[keep], diam[keep]
    order = np.argsort(times)
    times, diam = times[order], diam[order]
    print(f"sess {sess_id}: {len(times)} raw valid samples, median dt={np.median(np.diff(times)):.4f}s")

    diam_interp, bad_mask = blink_interpolate(times, diam, args.mad_thresh, args.pad_s)
    n_flagged = bad_mask.sum()
    print(f"sess {sess_id}: {n_flagged}/{len(times)} samples ({n_flagged/len(times):.1%}) "
          f"flagged as blink-affected and interpolated")

    diam_tonic = tonic_filter(times, diam_interp, args.tonic_sigma_s)

    pupil_raw_w = window_means(times, diam, window_centers, args.window_s)
    pupil_interp_w = window_means(times, diam_interp, window_centers, args.window_s)
    pupil_tonic_w = window_means(times, diam_tonic, window_centers, args.window_s)

    df = pd.DataFrame({
        "session_id": sess_id, "window_center_s": window_centers,
        "pupil_raw": pupil_raw_w, "pupil_blink_interp": pupil_interp_w, "pupil_tonic": pupil_tonic_w,
    })
    df.to_pickle(out_f)
    print(f"sess {sess_id}: -> {out_f.name}")


if __name__ == "__main__":
    main()
