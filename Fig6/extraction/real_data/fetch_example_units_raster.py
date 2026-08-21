import pickle
import numpy as np
from allensdk.brain_observatory.ecephys.ecephys_project_cache import EcephysProjectCache

MANIFEST = "/home/ge74coy/mnt/nasgroup/shared/visual_coding_allen/manifest.json"
SESS_ID = 839068429
EXAMPLE_UNITS = {
    "up": 951173134,
    "down": 951173212,
    "not_sig": 951173208,
}
SAVE_PATH = "/home/ge74coy/mnt/nasgroup/labmembers/fabioveneto/allen_np_cache/optodrive_results_factor3/real_data/example_opto_raster_sess_839068429.pkl"

cache = EcephysProjectCache.from_warehouse(manifest=MANIFEST)
session = cache.get_session_data(SESS_ID)

epochs = session.optogenetic_stimulation_epochs
trials = epochs[epochs["stimulus_name"].isin(["raised_cosine", "fast_pulses"])].sort_values("start_time")
print(f"{len(trials)} causal trials (raised_cosine + fast_pulses)")

trial_starts = trials["start_time"].to_numpy()
trial_stops = trials["stop_time"].to_numpy()
trial_durs = trial_stops - trial_starts
trial_stim = trials["stimulus_name"].to_numpy()
trial_level = trials["level"].to_numpy()

# short segment of the epochs table (first ~30s) to illustrate the full timeline,
# including the short single-pulse optotagging epochs interleaved with the causal trials
window_t0 = float(epochs["start_time"].min())
timeline = epochs[(epochs["start_time"] >= window_t0) & (epochs["start_time"] < window_t0 + 30)][
    ["start_time", "stop_time", "stimulus_name", "condition", "level", "duration"]
].copy()

unit_rasters = {}
for label, uid in EXAMPLE_UNITS.items():
    st = np.sort(session.spike_times[uid])
    trial_spikes = []
    for t0, dur in zip(trial_starts, trial_durs):
        lo, hi = t0 - dur, t0 + dur
        seg = st[(st >= lo) & (st < hi)] - t0
        trial_spikes.append(seg)
    unit_rasters[label] = {"unit_id": uid, "trial_spikes": trial_spikes}

out = {
    "session_id": SESS_ID,
    "trial_starts": trial_starts,
    "trial_stops": trial_stops,
    "trial_durs": trial_durs,
    "trial_stim": trial_stim,
    "trial_level": trial_level,
    "timeline": timeline,
    "unit_rasters": unit_rasters,
}
with open(SAVE_PATH, "wb") as f:
    pickle.dump(out, f)
print(f"saved -> {SAVE_PATH}")
for label, d in unit_rasters.items():
    n_spikes = sum(len(s) for s in d["trial_spikes"])
    print(f"  {label}: unit {d['unit_id']}, {n_spikes} spikes across {len(d['trial_spikes'])} trials")
