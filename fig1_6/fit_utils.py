"""Local tau-fit helpers (comp_cc, exp_decay, process_condition), copied from the
fig1_6 repo so this folder is self-contained. Used by sliding_timescale_locomotion.py."""
import warnings

import numpy as np
from scipy.optimize import curve_fit
from scipy.signal import correlate, correlation_lags


def comp_cc(x1, x2, maxTimeLag, binSize):
    nLagBins = int(np.ceil(maxTimeLag / binSize))
    nTrials, n = x1.shape
    ac = np.zeros((nTrials, nLagBins), dtype=float)
    for tr in range(nTrials):
        s1, s2 = x1[tr], x2[tr]
        corr_full = correlate(s1, s2, mode='full')
        lags_full = correlation_lags(n, n, mode='full')
        mask     = (lags_full >= 0) & (lags_full < nLagBins)
        lags_sel = lags_full[mask]
        overlap  = n - lags_sel
        ac[tr, lags_sel] = corr_full[mask] / overlap
    return ac


def exp_decay(x, A, tau_1, C):
    return A * np.exp(-x / tau_1) + C


def process_condition(ac_matrix, unit_ids, lags_fit, bin_size_ms, config_label, sess_idx, cond_name, area_name):
    records = []
    session_taus = []

    for n_idx in range(ac_matrix.shape[0]):
        y_fit_data = ac_matrix[n_idx]
        uid = unit_ids[n_idx]

        if np.all(np.isnan(y_fit_data)) or np.nanstd(y_fit_data) == 0:
            continue

        try:
            guess_A = max(1e-5, np.max(y_fit_data) - np.min(y_fit_data))
            p0_guess = [guess_A, 10.0, np.min(y_fit_data)]
            param_bounds = ([1e-2, 1e-3, -0.1], [1.01, np.inf, 0.1])

            with warnings.catch_warnings():
                warnings.simplefilter("ignore")

                popt, _ = curve_fit(
                    exp_decay,
                    lags_fit,
                    y_fit_data,
                    p0=p0_guess,
                    bounds=param_bounds,
                    maxfev=1000
                )

            A_hat, tau_hat, C_hat = popt

            tau_ms = tau_hat * bin_size_ms

            records.append({
                "Config": config_label,
                "Session": sess_idx,
                "Area": area_name,
                "Neuron_ID": uid,
                "Condition": cond_name,
                "Tau": tau_ms,
                "A_fit": A_hat,
                "C_fit": C_hat,
            })
            session_taus.append(tau_ms)

        except Exception:
            continue

    if session_taus:
        median_val = np.nanmedian(session_taus)
        records.append({
            "Config": config_label,
            "Session": sess_idx,
            "Area": area_name,
            "Condition": cond_name,
            "Tau_Median": median_val
        })

    return records
