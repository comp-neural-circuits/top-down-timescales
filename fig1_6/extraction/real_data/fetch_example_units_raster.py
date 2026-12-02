"""Fetch the spike rasters behind the methods-illustration panel (Fig. 1D) for one session.

Stores, for the fixed `down` and `not_sig` example units and for EVERY significantly
activated (sig_up) E unit of the session, (i) the spike times around each ~1 s causal
opto trial (raised_cosine, fast_pulses) and (ii) the unit's response to the short
(10 ms) optotagging pulses: baseline/evoked rates, evoked/(baseline + 1 Hz) ratio,
fraction of pulses with a spike 1-5 ms after onset, median first-spike latency.
The notebook (opto_e_response_analysis_final.ipynb) picks the positive example among
the sig_up candidates after excluding short-latency responders, i.e. units whose pulse
response looks like direct light activation rather than disinhibition.

Run on the cluster (needs the AllenSDK cache). Paths default to the cluster locations
below and can be overridden with --manifest / --results_root; the session and the fixed
units are module-level constants.
"""
import argparse
import pickle
import numpy as np
import pandas as pd
from allensdk.brain_observatory.ecephys.ecephys_project_cache import EcephysProjectCache

MANIFEST = "/home/ge74coy/mnt/nasgroup/shared/visual_coding_allen/manifest.json"
RESULTS_ROOT = "/home/ge74coy/mnt/nasgroup/labmembers/fabioveneto/allen_np_cache/optodrive_results_factor3/real_data"
SESS_ID = 839068429
FIXED_UNITS = {"down": 951173212, "not_sig": 951173208}
P_SIG = 0.05  # sig_up = delta_hz > 0 and p_wilcoxon < P_SIG, as in the notebook

# optotagging pulses and analysis windows: same values as extraction/real_data/config.json
PULSE_DUR_MIN, PULSE_DUR_MAX = 0.009, 0.020  # s; selects the 10 ms pulses
PULSE_RASTER_WIN = (-0.010, 0.025)           # s around pulse onset, stored per pulse
BASELINE_WIN = (-0.010, -0.002)              # s
EVOKED_WIN = (0.001, 0.009)                  # s
EARLY_WIN = (0.001, 0.005)                   # s; a spike here on many pulses = direct light activation

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--manifest", type=str, default=MANIFEST)
parser.add_argument("--results_root", type=str, default=RESULTS_ROOT)
args = parser.parse_args()
OPTO_RESPONSE_PKL = f"{args.results_root}/results_opto_e_response/opto_e_response_sess_{SESS_ID}.pkl"
SAVE_PATH = f"{args.results_root}/example_opto_raster_sess_{SESS_ID}.pkl"

cache = EcephysProjectCache.from_warehouse(manifest=args.manifest)
session = cache.get_session_data(SESS_ID)

epochs = session.optogenetic_stimulation_epochs
trials = epochs[epochs["stimulus_name"].isin(["raised_cosine", "fast_pulses"])].sort_values("start_time")
pulses = epochs[(epochs["duration"] > PULSE_DUR_MIN) & (epochs["duration"] < PULSE_DUR_MAX)].sort_values("start_time")
print(f"{len(trials)} causal trials (raised_cosine + fast_pulses), {len(pulses)} optotagging pulses")

trial_starts = trials["start_time"].to_numpy()
trial_stops = trials["stop_time"].to_numpy()
trial_durs = trial_stops - trial_starts
trial_stim = trials["stimulus_name"].to_numpy()
trial_level = trials["level"].to_numpy()
pulse_starts = pulses["start_time"].to_numpy()

# short segment of the epochs table (first ~30s) to illustrate the full timeline,
# including the short single-pulse optotagging epochs interleaved with the causal trials
window_t0 = float(epochs["start_time"].min())
timeline = epochs[(epochs["start_time"] >= window_t0) & (epochs["start_time"] < window_t0 + 30)][
    ["start_time", "stop_time", "stimulus_name", "condition", "level", "duration"]
].copy()


def causal_raster(st):
    trial_spikes = []
    for t0, dur in zip(trial_starts, trial_durs):
        seg = st[(st >= t0 - dur) & (st < t0 + dur)] - t0
        trial_spikes.append(seg)
    return trial_spikes


def pulse_response(st):
    pulse_spikes = []
    for t0 in pulse_starts:
        seg = st[(st >= t0 + PULSE_RASTER_WIN[0]) & (st < t0 + PULSE_RASTER_WIN[1])] - t0
        pulse_spikes.append(seg)
    n_base = np.array([((s >= BASELINE_WIN[0]) & (s < BASELINE_WIN[1])).sum() for s in pulse_spikes])
    n_ev = np.array([((s >= EVOKED_WIN[0]) & (s < EVOKED_WIN[1])).sum() for s in pulse_spikes])
    baseline_hz = n_base.mean() / (BASELINE_WIN[1] - BASELINE_WIN[0])
    evoked_hz = n_ev.mean() / (EVOKED_WIN[1] - EVOKED_WIN[0])
    early = np.array([((s >= EARLY_WIN[0]) & (s < EARLY_WIN[1])).any() for s in pulse_spikes])
    first = [s[s > 0].min() for s in pulse_spikes if (s > 0).any()]
    return {
        "pulse_spikes": pulse_spikes,
        "baseline_hz": float(baseline_hz),
        "evoked_hz": float(evoked_hz),
        "pulse_ratio": float(evoked_hz / (baseline_hz + 1.0)),
        "early_spike_frac": float(early.mean()),
        "median_first_spike_ms": float(1000 * np.median(first)) if first else float("nan"),
    }


def unit_record(uid):
    st = np.sort(session.spike_times[uid])
    rec = {"unit_id": int(uid), "trial_spikes": causal_raster(st)}
    rec.update(pulse_response(st))
    return rec


unit_rasters = {label: unit_record(uid) for label, uid in FIXED_UNITS.items()}

opto = pd.read_pickle(OPTO_RESPONSE_PKL)
sig_up = opto[(opto["delta_hz"] > 0) & (opto["p_wilcoxon"] < P_SIG)].sort_values("delta_hz", ascending=False)
up_candidates = {}
for _, row in sig_up.iterrows():
    rec = unit_record(int(row["unit_id"]))
    rec["delta_hz"] = float(row["delta_hz"])
    rec["p_wilcoxon"] = float(row["p_wilcoxon"])
    up_candidates[int(row["unit_id"])] = rec

out = {
    "session_id": SESS_ID,
    "trial_starts": trial_starts,
    "trial_stops": trial_stops,
    "trial_durs": trial_durs,
    "trial_stim": trial_stim,
    "trial_level": trial_level,
    "timeline": timeline,
    "pulse_starts": pulse_starts,
    "pulse_windows": {"raster": PULSE_RASTER_WIN, "baseline": BASELINE_WIN, "evoked": EVOKED_WIN, "early": EARLY_WIN},
    "unit_rasters": unit_rasters,
    "up_candidates": up_candidates,
}
with open(SAVE_PATH, "wb") as f:
    pickle.dump(out, f)
print(f"saved -> {SAVE_PATH}")
for label, d in unit_rasters.items():
    print(f"  {label}: unit {d['unit_id']}, pulse_ratio={d['pulse_ratio']:.2f}, early_spike_frac={d['early_spike_frac']:.2f}")
print(f"  {len(up_candidates)} sig_up candidates for the positive example:")
for uid, d in up_candidates.items():
    print(f"    unit {uid}: delta={d['delta_hz']:+.2f} Hz, p={d['p_wilcoxon']:.3g}, pulse_ratio={d['pulse_ratio']:.2f}, "
          f"early_spike_frac={d['early_spike_frac']:.2f}, median_first_spike={d['median_first_spike_ms']:.1f} ms")
