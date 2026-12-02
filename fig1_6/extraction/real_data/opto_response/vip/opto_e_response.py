"""Simplest possible causal test: for each VISp E unit, is its firing rate
different DURING the ~1s optogenetic activation pulses of the tagged Cre
population (VIP here; identical script to ../opto_sst_e_response/'s SST version)
vs. immediately BEFORE them?

Restricts to the two ~1s-duration opto conditions (raised_cosine, fast_pulses)
-- the 5/10ms single-pulse trials (used only for optotagging ID) are too brief
for a rate estimate. "Before" window for each trial is the same duration
immediately preceding that trial's own onset (paired design). Per-unit
significance via a paired Wilcoxon signed-rank test across trials.

Self-contained folder: local common.py copy. Reuses existing
cre_units_factor3_sess_*.pkl (optotagged VIP IDs, from the
optodrive_results_factor3_vip/real_data/results/ pipeline), read-only -- no need to redo optotagging.

Output (new folder, --save_dir): opto_e_response_sess_{sess_id}.pkl
    one row per E unit: rate_before_hz, rate_during_hz, delta_hz, p_wilcoxon, n_trials

Run:
    python opto_e_response.py --sess_id 794812542 --save_dir <new>
"""
import argparse
import os
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

PIPELINE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, PIPELINE_DIR)

import common
from allensdk.brain_observatory.ecephys.ecephys_project_cache import EcephysProjectCache


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sess_id", type=int, required=True)
    parser.add_argument("--config", type=str, default=os.path.join(PIPELINE_DIR, "config.json"))
    parser.add_argument("--manifest", type=str, default=None)
    parser.add_argument("--cre_units_dir", type=str, default=None,
                        help="Existing folder holding cre_units_factor{F}_sess_*.pkl (read-only).")
    parser.add_argument("--factor", type=int, default=3,
                        help="Optotagging factor_evoked used to name the cre_units file.")
    parser.add_argument("--save_dir", type=str, required=True)
    args = parser.parse_args()

    cfg      = common.load_config(args.config)
    manifest = args.manifest or cfg["paths"]["manifest"]
    save_dir = Path(args.save_dir)
    save_dir.mkdir(parents=True, exist_ok=True)
    sess_id  = args.sess_id

    out_f = save_dir / f"opto_e_response_sess_{sess_id}.pkl"
    if out_f.exists():
        print(f"Skipping (exists): {out_f.name}")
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

    opto_cfg = cfg["opto"]
    opto = session.optogenetic_stimulation_epochs
    trials = opto[(opto["duration"] >= opto_cfg["trial_duration_min"]) &
                 (opto["duration"] <= opto_cfg["trial_duration_max"])]
    print(f"sess {sess_id}: {len(trials)} qualifying opto trials "
          f"(duration in [{opto_cfg['trial_duration_min']}, {opto_cfg['trial_duration_max']}]s), "
          f"conditions: {trials['stimulus_name'].value_counts().to_dict()}")
    if len(trials) == 0:
        pd.DataFrame().to_pickle(out_f)
        print(f"sess {sess_id}: no qualifying opto trials -> empty output")
        return

    area       = cfg["shared"]["area"]
    amp_cutoff = cfg["shared"]["amp_cutoff"]
    t2p_exc_ms = cfg["shared"]["t2p_exc_ms"]
    units = session.units
    units = units[(units["ecephys_structure_acronym"] == area)
                  & (units["amplitude_cutoff"] <= amp_cutoff)
                  & (units["waveform_duration"].fillna(0) >= t2p_exc_ms)]
    e_unit_ids = [uid for uid in units.index.values if int(uid) not in cre_set]
    print(f"sess {sess_id}: {len(e_unit_ids)} {area} E units")

    trial_starts = trials["start_time"].to_numpy()
    trial_stops  = trials["stop_time"].to_numpy()
    trial_durs   = trial_stops - trial_starts
    before_lo    = trial_starts - trial_durs
    before_hi    = trial_starts

    rows = []
    for uid in e_unit_ids:
        st = np.sort(session.spike_times[uid])

        n_before = (np.searchsorted(st, before_hi, side="left")
                   - np.searchsorted(st, before_lo, side="left"))
        rate_before = n_before / trial_durs

        n_during = (np.searchsorted(st, trial_stops, side="left")
                   - np.searchsorted(st, trial_starts, side="left"))
        rate_during = n_during / trial_durs

        if np.allclose(rate_before, rate_during):
            p = 1.0
        else:
            _, p = wilcoxon(rate_during, rate_before, zero_method="wilcox")

        rows.append({
            "session_id":     sess_id,
            "unit_id":        int(uid),
            "rate_before_hz": float(rate_before.mean()),
            "rate_during_hz": float(rate_during.mean()),
            "delta_hz":       float(rate_during.mean() - rate_before.mean()),
            "p_wilcoxon":     float(p),
            "n_trials":       int(len(trials)),
        })

    df = pd.DataFrame(rows)
    df.to_pickle(out_f)
    n_up   = int(((df["delta_hz"] > 0) & (df["p_wilcoxon"] < 0.05)).sum())
    n_down = int(((df["delta_hz"] < 0) & (df["p_wilcoxon"] < 0.05)).sum())
    print(f"sess {sess_id}: {len(df)} E units -> {out_f.name}")
    print(f"sess {sess_id}: sig UP={n_up}  sig DOWN={n_down}  (of {len(df)}, p<0.05 paired Wilcoxon)")


if __name__ == "__main__":
    main()
