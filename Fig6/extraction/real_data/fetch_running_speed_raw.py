"""Raw session.running_speed dump, no windowing -- one row per running_speed interval
as returned by the Allen SDK (start_time, end_time, velocity in cm/s), exactly the
DataFrame documented in the ecephys_session tutorial's "Running speed" section.

Output (new folder, --save_dir): raw_running_speed_sess_{sess_id}.pkl
    columns: session_id, start_time, end_time, velocity

Run:
    python fetch_running_speed_raw.py --sess_id 794812542 --manifest <manifest.json> --save_dir <new>
"""
import argparse
from pathlib import Path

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

    out_f = save_dir / f"raw_running_speed_sess_{sess_id}.pkl"
    if out_f.exists():
        print(f"Skipping (exists): {out_f.name}")
        return

    cache = EcephysProjectCache.from_warehouse(manifest=args.manifest)
    session = cache.get_session_data(sess_id)

    rs = session.running_speed.copy()
    rs.insert(0, "session_id", sess_id)
    rs = rs[["session_id", "start_time", "end_time", "velocity"]]
    rs.to_pickle(out_f)
    print(f"sess {sess_id}: {len(rs)} raw running_speed intervals -> {out_f.name}")


if __name__ == "__main__":
    main()
