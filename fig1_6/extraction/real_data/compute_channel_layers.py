"""One-time: compute cortical layer per channel from CCF coordinates.

Reuses the exact get_structure_ids / get_layer_name logic from
Fig6_old/allen_data_analysis_preprocessing_sessions.ipynb (and its utils_data.py):
maps each channel's (anterior_posterior, dorsal_ventral, left_right) CCF coordinate
(in um) to a 10um annotation-volume voxel, looks up the structure id there, maps to
a structure acronym via the CCF structure tree, then extracts the layer number from
the acronym (e.g. "VISp5" -> 5, "VISp2/3" -> 2, non-layered structures -> 0).

Needs the CCF annotation volume + structure tree, which only live on `naspersonal`
(not mounted locally) -- run this on cochlea (10.157.154.4) or the SLURM cluster.

Output: channels_with_layer.pkl (all channels, not just SST/VISp -- reusable),
columns: id, ecephys_probe_id, ecephys_structure_acronym, cortical_layer.

Run:
    python compute_channel_layers.py

Paths default to the cluster locations below; override them with
--channels_csv / --annotation_dir / --out_path.
"""
import argparse
import os
import re

import numpy as np
import pandas as pd

CHANNELS_CSV = "/home/ge74coy/mnt/nasgroup/labmembers/fabioveneto/allen_np_cache/channels.csv"
ANNOTATION_DIR = "/home/ge74coy/mnt/naspersonal/data_analysis/ccf_volumes/"
OUT_PATH = "/home/ge74coy/mnt/nasgroup/labmembers/fabioveneto/allen_np_cache/optodrive_results_factor3/real_data/channels_with_layer.pkl"


def get_layer_name(acronym):
    # for how it's written L2/3 will just be [2]. Other layers (except 3) are the same
    try:
        layer = int(re.findall(r'\d+', str(acronym))[0])
        if layer == 3:
            layer = 0
        return layer
    except IndexError:
        return 0


def get_structure_ids(df, annotations):
    x = (df.anterior_posterior_ccf_coordinate.values / 10).astype('int')
    y = (df.dorsal_ventral_ccf_coordinate.values / 10).astype('int')
    z = (df.left_right_ccf_coordinate.values / 10).astype('int')

    x[x < 0] = 0
    y[y < 0] = 0
    z[z < 0] = 0

    structure_ids = annotations[x, y, z] - 1  # annotation volume is Matlab-indexed
    return structure_ids


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--channels_csv", type=str, default=CHANNELS_CSV)
    parser.add_argument("--annotation_dir", type=str, default=ANNOTATION_DIR)
    parser.add_argument("--out_path", type=str, default=OUT_PATH)
    args = parser.parse_args()

    print("Loading CCF annotation volume + structure tree...")
    annotations = np.load(os.path.join(args.annotation_dir, "annotation_volume_10um_by_index.npy"))
    structure_tree = pd.read_csv(os.path.join(args.annotation_dir, "ccf_structure_tree.csv"), index_col=0)
    print("Imported annotation tables")

    print("Loading channels.csv...")
    channels = pd.read_csv(args.channels_csv)
    print(f"  {len(channels)} channels total")

    # Same filter as the reference notebook: keep only channels with a valid CCF
    # registration (invalid/missing coordinates read as <= 0 or NaN).
    valid = channels["anterior_posterior_ccf_coordinate"] > 0
    channels = channels.loc[valid].copy()
    print(f"  {len(channels)} channels with valid CCF coordinates")

    structure_ids = get_structure_ids(channels, annotations)
    structure_acronyms = structure_tree.loc[structure_ids].acronym.to_numpy()
    channels["cortical_layer"] = [get_layer_name(a) for a in structure_acronyms]

    out = channels[["id", "ecephys_probe_id", "ecephys_structure_acronym", "cortical_layer"]]
    out.to_pickle(args.out_path)
    print(f"Saved {len(out)} rows -> {args.out_path}")
    print(out["cortical_layer"].value_counts().sort_index())


if __name__ == "__main__":
    main()
