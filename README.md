# Metastability project — simulation and analysis code

Code for the paper's simulations and data analyses: a 4-population spiking network
(excitatory E cells plus PV, SST, and VIP inhibitory cells) with clustered E
assemblies that show metastable on/off switching. The experiments ask how
cell-type-specific input modulation reshapes those metastable dynamics — in spiking
simulations, in mean-field theory, and in Allen Institute Neuropixels recordings.

Two network variants run through the whole paper:

| Variant | SST→E synapses | Filename suffix |
|---|---|---|
| **DirNet** | plastic (Hebbian STDP) | `_disnet_` |
| **IndNet** | static | `_inhnet_` |

fig5 generalizes this binary switch into a continuous mixture: `percentage_dis_inh`
sets the fraction of SST cells whose SST→E synapses are plastic (suffix `_mixed_`).

## Repository map

| Folder | Contents |
|---|---|
| `fig2/` | Trains the spiking network (DisNet / InhNet). Every simulation in fig3_4 and fig7 loads the weight snapshots produced here. |
| `fig3_4/` | Spontaneous-activity modulation: constant input-rate change to one cell type, effect on metastable assembly dynamics. Also contains `mean_field_matlab/`, the mean-field theory (MATLAB). |
| `fig7/` | Assembly learning under modulation: with plasticity on, the existing assemblies are re-stimulated with reshuffled membership (rearranging). |
| `fig5/` | Mixed-plasticity networks (`percentage_dis_inh`), with their own training, spontaneous modulation, and learning pipelines. |
| `fig1_6/` | Allen Neuropixels analysis: optogenetic SST/PV activation splits V1 E units into up/down responders; model-side controls reproduce the effect. |
| `utils.jl` | Shared Julia helpers (spike loading, rasters, assembly dwell-time metrics), `include`d by every simulation script and Julia notebook. |
| `parameters_generator.ipynb` | Generates the `parameters_*.txt` sweep files consumed by the `run_simulation_parallel_*.sh` drivers, each with its own fixed random seed (see "Sweep files" below). |

Each figure folder has its own README with the full pipeline for that figure.

## Workflow overview

1. **Train networks** — `fig2/training_final.jl` (DisNet/InhNet) or
   `fig5/training_mixed_final.jl` (mixed). Training takes hours; snapshots are saved
   at fixed simulation times, and all downstream scripts load the snapshot at
   `weight_time = 570_000` ms.
2. **Run modulation simulations** — each figure folder has one or more
   `modulation_*.jl` scripts driven by `parameters_*.txt` sweep files through
   `run_simulation_parallel_*.sh` launchers (Linux only; see below).
3. **Analyze** — per figure, a Julia notebook (`*_jl.ipynb`) reduces raw spikes to
   dwell times, rates, autocorrelations, etc., then a Python notebook (`*_py.ipynb`
   or `*_plots.ipynb` / `*_analysis*.ipynb`) makes the publication figures.
4. **Allen data (fig1_6)** — independent of the training pipeline; raw data is
   downloaded through the AllenSDK, processed by the scripts in `fig1_6/extraction/`,
   and analyzed in the three fig1_6 notebooks.
5. **Mean-field theory** (`fig3_4/mean_field_matlab/`) — independent of all trained
   weights; MATLAB with the Signal Processing Toolbox.

## Requirements

**Julia** (notebooks were run on 1.11.5 and 1.12.6): the repository root ships a
`Project.toml` with every Julia dependency and a `Manifest.toml` resolved with
Julia 1.12.6 — install them with
`julia --project=. -e 'using Pkg; Pkg.instantiate()'`. The versions in use when the
figures were first produced were not recorded.
Every script must run inside this project: `julia --project=<repo root> script.jl`
(or `export JULIA_PROJECT=<repo root>`); the launchers pass the flag themselves.
The Julia notebooks need a Julia Jupyter kernel, which is not part of the project:
install IJulia once in your default environment (`julia -e 'using Pkg; Pkg.add("IJulia")'`);
its kernel activates the repository project automatically. Three notebooks were saved
with a `julia-1.11` kernel and the others with `julia-1.12`: pick the one you have.
Note: the simulations use **`JLD`** (the original HDF5-backed package), not `JLD2` —
all `.jld` outputs are HDF5 files and can also be opened from Python with `h5py`.

**Python** (3.11). One environment covers every Python notebook and the fig1_6
extraction scripts: `requirements-allen.txt` (the `allen` conda environment the
notebooks were run in). Add `jupyter` / `ipykernel` to execute the notebooks and
select that environment as the kernel. Versions are unpinned.

**MATLAB** — 2025b with the Signal Processing Toolbox, only for
`fig3_4/mean_field_matlab/` (precompiled MEX binaries are included for Linux,
Intel/Apple-Silicon macOS, and Windows).

**OS** — the `run_simulation_parallel_*.sh` launchers use GNU `free -m` to gate on
available RAM, so they run on **Linux only**, and they assume a large shared-memory
machine (they wait until 70–170 GB of RAM is free before launching the next job).
Individual `julia --project=<repo root> script.jl` invocations work anywhere.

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

1. `BASE_DATA` in each `.jl` script: near the bottom of the training, modulation and
   fig5 learning scripts; near the top of the fig7 learning script and of the
   `fig1_6/extraction/model/` scripts; mid-file in `fig3_4/raster_plotting.jl`;
2. `base_data` in the first code cells of each analysis/plotting notebook
   (`fig3_4/modulation_plotting_py.ipynb` sets it in two cells).

The simulation scripts create their own output directories (`parameters/`, the
per-modulation `rs/`/`rv/` subfolders, `results/`). Not every notebook does: the
fig7/fig5 learning notebooks, the fig1_6 notebooks and `fig3_4/raster_plotting.jl` save
into `plots/` or `results/` folders that must already exist.
fig1_6 is the exception to the base-variable scheme: its paths are centralized in
`fig1_6/control.json` and its extraction configs.

Below the base directory the **data subfolders have fixed names that predate the
current figure numbering**, so a code folder and its data folder are named
differently. Do not rename one to match the other:

| Code folder | Data subfolder(s) under the base directory |
|---|---|
| `fig2/` | `Fig_supp_training/` |
| `fig3_4/` | `Fig2/` |
| `fig7/` | `Fig3/learning_task/rearranging/` |
| `fig5/` | `Fig5_training/` (training), `Fig5/` (modulation), `Fig5/learning_task/rearranging/` (learning) |
| `fig1_6/` | `Fig6/` (figures); the model-control inputs are the `Fig2/results/` and `Fig5/results/` trees and two `Fig2_/Fig5_results_model_frac_up_control` folders named in `control.json` |

## Sweep files

`parameters_generator.ipynb` writes five of the six tracked `parameters_*.txt` files
(fig3_4 SST and VIP, fig7 learning, fig5 SST and VIP). Each writer seeds the random
generator with its own fixed value before drawing the trained-network seed of every
run, so re-running the notebook, in any cell order, reproduces the tracked files.
Julia does not guarantee identical random streams across Julia versions, so the
tracked files (written with Julia 1.12.6) are the reference.
`fig5/learning_task/parameters_SST_task_learning_rearranging.txt` has no generator cell.

## Data

- **Simulation outputs are not included** — the repository ships code and parameter
  files only. Reproducing a figure means running training + modulation first (or
  obtaining the intermediate result files separately).
- **Allen Neuropixels data** is downloaded automatically by the AllenSDK
  (`EcephysProjectCache`) on first use; `fig1_6/extraction/` documents the pipeline.
