"""Phase 0 — Optotagging: identify Cre-positive SST units for one session.

Saves {save_dir}/cre_units_factor{F}_sess_{sess_id}.pkl

Only needs to run once per session. Phases 1–3 load the saved result; if the
file is missing they recompute it inline via common.get_cre_units.

Run (directly, once per session index):
    python phase0_optotagging.py --session_idx 0
"""
import argparse
import os
import pickle
import sys
from pathlib import Path

PIPELINE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, PIPELINE_DIR)

import common
from allensdk.brain_observatory.ecephys.ecephys_project_cache import EcephysProjectCache


def main():
    parser = argparse.ArgumentParser(
        description="Phase 0: compute optotagging for one SST session."
    )
    parser.add_argument("--session_idx", type=int, required=True,
                        help="Positional index into the Sst/VISp session list.")
    parser.add_argument("--config",   type=str,
                        default=os.path.join(PIPELINE_DIR, "config.json"))
    parser.add_argument("--manifest", type=str, default=None,
                        help="Override manifest path from config.")
    parser.add_argument("--save_dir", type=str, default=None,
                        help="Override results_dir from config.")
    args = parser.parse_args()

    cfg      = common.load_config(args.config)
    manifest = args.manifest or cfg["paths"]["manifest"]
    save_dir = Path(args.save_dir or cfg["paths"]["results_dir"])
    save_dir.mkdir(parents=True, exist_ok=True)

    cache       = EcephysProjectCache.from_warehouse(manifest=manifest)
    session_ids = common.get_session_ids(cache, cfg)

    if args.session_idx >= len(session_ids):
        print(f"session_idx {args.session_idx} out of range ({len(session_ids)} sessions)")
        return

    sess_id = session_ids[args.session_idx]
    print(f"Session {args.session_idx}: Allen ID {sess_id}")

    factor = cfg["optotagging"]["factor_evoked"]
    out_f  = save_dir / f"cre_units_factor{factor}_sess_{sess_id}.pkl"

    if out_f.exists():
        print(f"Skipping (exists): {out_f}")
        return

    session   = cache.get_session_data(sess_id)
    cre_units = common.optotag_session(session, cfg)

    with open(out_f, "wb") as f:
        pickle.dump(cre_units, f)
    print(f"  {len(cre_units)} optotagged SST units → {out_f.name}")


if __name__ == "__main__":
    main()
