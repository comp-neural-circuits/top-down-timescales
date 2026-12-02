"""Negative control for the causal opto before/during analysis: identical paired
before/during rate-change methodology, applied to the `flashes` visual stimulus
(full-field luminance flash, ~250ms, no optogenetics involved at all) instead of the
opto pulses. If E units show a similarly bidirectional (up/down) significant response
to a plain visual flash as they do to opto activation, that's evidence the opto result
reflects a generic visually/luminance-evoked response (e.g. light leaking into the
retina) rather than something specific to SST/PV circuit activation. Allen's own
optotagging tutorial explicitly notes that stimuli longer than ~10ms risk being
"contaminated by visually driven activity" -- this tests that directly using a stimulus
that is visual and nothing else.

E-unit selection and cre_units handling are identical to ../opto_sst_e_response/'s
opto_e_response.py (self-contained, local common.py copy) -- only the trial source
changes (session.stimulus_presentations, stimulus_name=="flashes", instead of
session.optogenetic_stimulation_epochs).

Output (new folder, --save_dir): flash_e_response_sess_{sess_id}.pkl
    one row per E unit: rate_before_hz, rate_during_hz, delta_hz, p_wilcoxon, n_trials

Run:
    python fetch_flash_response.py --sess_id 794812542 --cre_units_dir <existing> \
        --factor 3 --save_dir <new>
"""
import argparse
import os
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

from allensdk.brain_observatory.ecephys.ecephys_project_cache import EcephysProjectCache


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sess_id", type=int, required=True)
    parser.add_argument("--manifest", type=str, required=True)
    parser.add_argument("--cre_units_dir", type=str, required=True,
                        help="Existing folder holding cre_units_factor{F}_sess_*.pkl (read-only).")
    parser.add_argument("--factor", type=int, default=3)
    parser.add_argument("--area", type=str, default="VISp")
    parser.add_argument("--amp_cutoff", type=float, default=0.01)
    parser.add_argument("--t2p_exc_ms", type=float, default=0.35)
    parser.add_argument("--save_dir", type=str, required=True)
    args = parser.parse_args()

    save_dir = Path(args.save_dir)
    save_dir.mkdir(parents=True, exist_ok=True)
    sess_id = args.sess_id

    out_f = save_dir / f"flash_e_response_sess_{sess_id}.pkl"
    if out_f.exists():
        print(f"Skipping (exists): {out_f.name}")
        return

    cre_f = Path(args.cre_units_dir) / f"cre_units_factor{args.factor}_sess_{sess_id}.pkl"
    if not cre_f.exists():
        print(f"ERROR: cre_units file missing: {cre_f}")
        sys.exit(1)
    with open(cre_f, "rb") as f:
        cre_units = pickle.load(f)
    cre_set = set(int(u) for u in cre_units)
    print(f"sess {sess_id}: {len(cre_units)} optotagged units (reused, not recomputed)")

    cache = EcephysProjectCache.from_warehouse(manifest=args.manifest)
    session = cache.get_session_data(sess_id)

    sp = session.stimulus_presentations
    flashes = sp[sp["stimulus_name"] == "flashes"]
    print(f"sess {sess_id}: {len(flashes)} flash trials, "
          f"duration={flashes['duration'].median():.4f}s (median), "
          f"colors: {flashes['color'].value_counts().to_dict() if 'color' in flashes.columns else 'n/a'}")
    if len(flashes) == 0:
        pd.DataFrame().to_pickle(out_f)
        print(f"sess {sess_id}: no flash trials -> empty output")
        return

    units = session.units
    units = units[(units["ecephys_structure_acronym"] == args.area)
                  & (units["amplitude_cutoff"] <= args.amp_cutoff)
                  & (units["waveform_duration"].fillna(0) >= args.t2p_exc_ms)]
    e_unit_ids = [uid for uid in units.index.values if int(uid) not in cre_set]
    print(f"sess {sess_id}: {len(e_unit_ids)} {args.area} E units")

    trial_starts = flashes["start_time"].to_numpy()
    trial_stops = flashes["stop_time"].to_numpy()
    trial_durs = trial_stops - trial_starts
    before_lo = trial_starts - trial_durs
    before_hi = trial_starts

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
            "n_trials":       int(len(flashes)),
        })

    df = pd.DataFrame(rows)
    df.to_pickle(out_f)
    n_up   = int(((df["delta_hz"] > 0) & (df["p_wilcoxon"] < 0.05)).sum())
    n_down = int(((df["delta_hz"] < 0) & (df["p_wilcoxon"] < 0.05)).sum())
    print(f"sess {sess_id}: {len(df)} E units -> {out_f.name}")
    print(f"sess {sess_id}: sig UP={n_up}  sig DOWN={n_down}  (of {len(df)}, p<0.05 paired Wilcoxon)")


if __name__ == "__main__":
    main()
