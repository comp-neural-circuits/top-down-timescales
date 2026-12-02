"""Sliding intrinsic-timescale helpers (fig1_6 extraction).

Library used by ``phase2_timescales.py``: for one Allen ecephys session, bin V1
units over the single longest spontaneous block and slide a window to fit one
intrinsic timescale (classical autocorrelation + exponential) per (unit, window),
also recording the time-weighted mean running speed in each window.

Not a standalone CLI -- only the helper functions are kept here (phase 2 imports them).
"""
import os
import sys

import numpy as np

# --- local helpers (self-contained folder) ------------------------------------
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fit_utils import comp_cc, exp_decay, process_condition

# --- analysis constants (defaults for compute_sliding_tau) --------------------
STEP_S      = 2.0      # s, slide between consecutive windows
MAXLAG_S    = 1.0      # s, max autocorrelation lag for the exponential fit
MIN_RATE_HZ = 1.0      # Hz; units below this mean rate in a window -> no fit
AREA        = "VISp"


def longest_spontaneous_block(session):
    """Return (t0, t1) of the single longest 'spontaneous' epoch, or None."""
    epochs = session.get_stimulus_epochs()
    spont = epochs[epochs["stimulus_name"] == "spontaneous"]
    if len(spont) == 0:
        return None
    dur = (spont["stop_time"] - spont["start_time"]).to_numpy()
    i = int(np.argmax(dur))
    return float(spont["start_time"].to_numpy()[i]), float(spont["stop_time"].to_numpy()[i])


def bin_units_in_window(session, unit_ids, t0, t1, bin_size):
    """Bin spikes of each unit at bin_size on a fixed grid aligned to [t0, t1]."""
    edges = np.arange(t0, t1 + bin_size, bin_size)
    counts = np.vstack([
        np.histogram(session.spike_times[uid], bins=edges)[0] for uid in unit_ids
    ]).astype(float)
    return counts, edges


def window_mean_speed(rs, w0, w1):
    """Time-weighted mean running speed over [w0, w1]."""
    sub = rs[(rs["end_time"] > w0) & (rs["start_time"] < w1)]
    if len(sub) == 0:
        return np.nan
    starts = np.clip(sub["start_time"].to_numpy(), w0, w1)
    stops = np.clip(sub["end_time"].to_numpy(), w0, w1)
    dur = stops - starts
    tot = dur.sum()
    if tot <= 0:
        return np.nan
    return float(np.sum(dur * sub["velocity"].to_numpy()) / tot)


def r_squared(y, yhat):
    ss_res = np.sum((y - yhat) ** 2)
    ss_tot = np.sum((y - np.mean(y)) ** 2)
    if ss_tot == 0:
        return np.nan
    return 1.0 - ss_res / ss_tot


def compute_sliding_tau(session_idx, unit_ids, counts, edges, rs, bin_size, window_s,
                        step_s=STEP_S, maxlag_s=MAXLAG_S, min_rate_hz=MIN_RATE_HZ):
    """Slide the window over a binned block and fit one tau per (unit, window).

    counts   : (n_units, n_bins) spike counts on the bin_size grid given by ``edges``.
    rs       : running_speed DataFrame (start_time, end_time, velocity).
    bin_size : bin width in seconds.
    window_s : window length in seconds.
    step_s   : slide between consecutive windows in seconds.
    maxlag_s : max autocorrelation lag for the exponential fit in seconds.
    min_rate_hz : units below this mean rate in a window get no fit.
    Returns (rows, n_windows).
    """
    win_bins  = int(round(window_s / bin_size))
    step_bins = int(round(step_s / bin_size))
    lag_bins  = int(round(maxlag_s / bin_size))

    n_bins = counts.shape[1]
    uid_to_row = {uid: i for i, uid in enumerate(unit_ids)}
    min_count = min_rate_hz * window_s
    lags_fit = np.arange(1, lag_bins)
    bin_ms = bin_size * 1000.0

    rows = []
    n_windows = 0
    for w in range(0, n_bins - win_bins + 1, step_bins):
        n_windows += 1
        seg = counts[:, w:w + win_bins]                # (n_units, win_bins)
        w0 = edges[w]
        w1 = w0 + window_s
        wc = w0 + window_s / 2.0
        mean_speed = window_mean_speed(rs, w0, w1)

        seg_sum = seg.sum(axis=1)
        seg_std = seg.std(axis=1)
        rate_hz = seg_sum / window_s

        ac = np.full((len(unit_ids), lag_bins), np.nan)
        for u in range(len(unit_ids)):
            if seg_sum[u] < min_count or seg_std[u] == 0:
                continue
            z = (seg[u] - seg[u].mean()) / seg_std[u]
            ac[u] = comp_cc(z[None, :], z[None, :], lag_bins, 1)[0]

        recs = process_condition(ac[:, 1:lag_bins], unit_ids, lags_fit,
                                 bin_ms, "spont", session_idx, "spont", AREA)
        for rec in recs:
            if "Neuron_ID" not in rec:             # skip the Tau_Median summary row
                continue
            uid = rec["Neuron_ID"]
            u = uid_to_row[uid]
            tau_bins = rec["Tau"] / bin_ms
            yhat = exp_decay(lags_fit, rec["A_fit"], tau_bins, rec["C_fit"])
            rows.append({
                "session": session_idx,
                "unit_id": uid,
                "window_idx": w,
                "window_center_s": wc,
                "tau_ms": rec["Tau"],
                "A_fit": rec["A_fit"],
                "C_fit": rec["C_fit"],
                "r2": r_squared(ac[u, 1:lag_bins], yhat),
                "ac_first3": ac[u, 1:4].tolist(),
                "mean_speed": mean_speed,
                "mean_rate_hz": float(rate_hz[u]),
            })
    return rows, n_windows
