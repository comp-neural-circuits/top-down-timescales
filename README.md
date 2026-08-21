# Metastability project — simulation and analysis code

Code for the paper's simulations and data analyses: a 4-population spiking network
(excitatory E cells plus PV, SST, and VIP inhibitory cells) with clustered E
assemblies that show metastable on/off switching. The experiments ask how
cell-type-specific input modulation reshapes those metastable dynamics — in spiking
simulations, in mean-field theory, and in Allen Institute Neuropixels recordings.

Two network variants run through the whole paper:

| Variant | SST→E synapses | Filename suffix |
|---|---|---|
| **DisNet** | plastic (Hebbian STDP) | `_disnet_` |
| **InhNet** | static | `_inhnet_` |

Fig5 generalizes this binary switch into a continuous mixture: `percentage_dis_inh`
sets the fraction of SST cells whose SST→E synapses are plastic (suffix `_mixed_`).

## Repository map

| Folder | Contents |
|---|---|
| `fig_supp_training/` | Trains the spiking network (DisNet / InhNet). Every simulation in Fig2 and Fig3 loads the weight snapshots produced here. |
| `Fig2/` | Spontaneous-activity modulation: constant input-rate change to one cell type, effect on metastable assembly dynamics. Also contains `mean_field_matlab/`, the mean-field theory (MATLAB). |
| `Fig3/` | Task decoding (stimulus-evoked assembly activation + classifier) and assembly learning (forming new assemblies / rearranging existing ones) under modulation. |
| `Fig5/` | Mixed-plasticity networks (`percentage_dis_inh`), with their own training, spontaneous modulation, task/decoder, and learning pipelines. |
| `Fig6/` | Allen Neuropixels analysis: optogenetic SST/PV activation splits V1 E units into up/down responders; model-side controls reproduce the effect. |
| `utils.jl` | Shared Julia helpers (spike loading, rasters, assembly dwell-time metrics), `include`d by every simulation script and Julia notebook. |
| `parameters_generator.ipynb` | Generates the `parameters_*.txt` sweep files consumed by the `run_simulation_parallel_*.sh` drivers. |

Each figure folder has its own README with the full pipeline for that figure.

## Workflow overview

1. **Train networks** — `fig_supp_training/training_final.jl` (DisNet/InhNet) or
   `Fig5/training_mixed_final.jl` (mixed). Training takes hours; snapshots are saved
   at fixed simulation times, and all downstream scripts load the snapshot at
   `weight_time = 570_000` ms.
2. **Run modulation simulations** — each figure folder has one or more
   `modulation_*.jl` scripts driven by `parameters_*.txt` sweep files through
   `run_simulation_parallel_*.sh` launchers (Linux only; see below).
3. **Analyze** — per figure, a Julia notebook (`*_jl.ipynb`) reduces raw spikes to
   dwell times, rates, autocorrelations, etc., then a Python notebook (`*_py.ipynb`
   or `*_plots.ipynb` / `*_analysis*.ipynb`) makes the publication figures.
4. **Allen data (Fig6)** — independent of the training pipeline; raw data is
   downloaded through the AllenSDK, processed by the scripts in `Fig6/extraction/`,
   and analyzed in the two Fig6 notebooks.
5. **Mean-field theory** (`Fig2/mean_field_matlab/`) — independent of all trained
   weights; pure MATLAB.

## Requirements

**Julia** (notebooks were run on 1.11.5 and 1.12.6): the repository root ships a
`Project.toml` with every Julia dependency — activate it with
`julia --project=. -e 'using Pkg; Pkg.instantiate()'`. Exact versions were not
pinned when the figures were produced (no `Manifest.toml` is shipped).
Note: the simulations use **`JLD`** (the original HDF5-backed package), not `JLD2` —
all `.jld` outputs are HDF5 files and can also be opened from Python with `h5py`.
The task/decoder scripts additionally need `PyCall` with `numpy` importable.

**Python** (3.11). Two `requirements-*.txt` files at the repository root match the
conda environments the notebooks reference by kernel name:

| Env / kernel | Used for | Manifest |
|---|---|---|
| `allen` | Fig2/Fig5/Fig6 plotting and Allen analysis | `requirements-allen.txt` |
| `metastability` | decoder notebooks (`Fig3/decoder_task`, `Fig5/decoder_task`) | `requirements-metastability.txt` |

A single environment containing the union of these packages also works. Versions
are unpinned (see above).

**MATLAB** — 2025b, only for `Fig2/mean_field_matlab/` (precompiled MEX binaries
are included for Linux, Intel/Apple-Silicon macOS, and Windows).

**OS** — the `run_simulation_parallel_*.sh` launchers use GNU `free -m` to gate on
available RAM, so they run on **Linux only**, and they assume a large shared-memory
machine (they wait until 70–170 GB of RAM is free before launching the next job).
Individual `julia script.jl` invocations work anywhere.

## Path configuration (read before running anything)

Code-to-code references are **relative**: simulation scripts locate `utils.jl` and
each other via `@__DIR__`, the `.sh` launchers resolve their parameter file and
Julia script relative to their own location, and notebooks import shared helpers
via paths relative to the notebook's folder. Nothing needs editing there.

**Data** paths are centralized in a single base-directory variable per file, whose
default points at the lab cluster's storage
(`/home/ge74coy/mnt/nasgroup/labmembers/fabioveneto/metastability_project_overall/`
on Linux, `/Volumes/c1n/labmembers/fabioveneto/metastability_project_overall/` for
the same storage mounted on macOS). To run on your own machine, edit **one line
per file**:

1. `BASE_DATA` near the bottom of each `.jl` simulation script;
2. `base_data` in the first cell of each analysis/plotting notebook.

Output directories (`parameters/`, the per-modulation `rs/`/`rv/` subfolders,
`results/`, `plots/`) are created automatically by the scripts and notebooks.
Fig6 is the exception to the base-variable scheme: its paths are centralized in
`Fig6/control.json` and its extraction configs.

## Data

- **Simulation outputs are not included** — the repository ships code and parameter
  files only. Reproducing a figure means running training + modulation first (or
  obtaining the intermediate result files separately).
- **Allen Neuropixels data** is downloaded automatically by the AllenSDK
  (`EcephysProjectCache`) on first use; `Fig6/extraction/` documents the pipeline.
