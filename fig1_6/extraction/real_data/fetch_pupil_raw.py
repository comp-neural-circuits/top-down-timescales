"""Raw pupil trace dump, no windowing -- one row per valid eye-tracking sample.

Same recipe as fetch_pupil.py (effective diameter = 2*sqrt(width*height), NaN/blink
samples dropped) but skips the per-window averaging step entirely.

Output (new folder, --save_dir): raw_pupil_sess_{sess_id}.pkl
    columns: session_id, time, pupil (empty if the session has no eye-tracking data)

Run:
    python fetch_pupil_raw.py --sess_id 794812542 --manifest <manifest.json> --save_dir <new>
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from allensdk.brain_observatory.ecephys.ecephys_project_cache import EcephysProjectCache


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sess_id", type=int, required=True)
    parser.add_argument("--manifest", type=str, required=True)
    parser.add_argument("--save_dir", type=str, required=True)
    args = parser.parse_args()

    save_dir = Path(args.save_dir)
    save_dir.mkdir(parents=True, exist_ok=True)
    sess_id = args.sess_id

    out_f = save_dir / f"raw_pupil_sess_{sess_id}.pkl"
    if out_f.exists():
        print(f"Skipping (exists): {out_f.name}")
        return

    cache = EcephysProjectCache.from_warehouse(manifest=args.manifest)
    session = cache.get_session_data(sess_id)

    pup = session.get_pupil_data()
    if pup is None or len(pup) == 0:
        pd.DataFrame(columns=["session_id", "time", "pupil"]).to_pickle(out_f)
        print(f"sess {sess_id}: no eye-tracking data -> empty output")
        return

    times = pup.index.to_numpy(dtype=float)
    diam = 2.0 * np.sqrt(pup["pupil_width"].to_numpy(dtype=float)
                         * pup["pupil_height"].to_numpy(dtype=float))
    keep = np.isfinite(times) & np.isfinite(diam)
    times, diam = times[keep], diam[keep]
    order = np.argsort(times)

    df = pd.DataFrame({"session_id": sess_id, "time": times[order], "pupil": diam[order]})
    df.to_pickle(out_f)
    print(f"sess {sess_id}: {len(df)} raw valid pupil samples -> {out_f.name}")


if __name__ == "__main__":
    main()
