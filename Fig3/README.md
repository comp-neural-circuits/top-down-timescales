# Fig3 — task decoding and assembly learning under modulation

Two analyses on top of the pretrained networks (both load the
`../fig_supp_training/` snapshots at `weight_time = 570_000` ms):

1. **Task decoding** (`decoder_task/`) — stimulate one assembly and ask how
   quickly and reliably the stimulus identity can be decoded from the population
   response, with and without cell-type-specific modulation.
2. **Assembly learning** (`learning_task/`) — with plasticity switched back on,
   can the network rearrange its existing assemblies, and how does VIP modulation
   change that?

Note: unlike Fig2, the decoder simulation script imports `PyCall`/`numpy` (it saves
rasters as `.npy` for the Python decoder), so Julia needs a working PyCall setup.

## `decoder_task/`

| File | Role |
|---|---|
| `modulation_start_bash_latency.jl` | Simulation: 12 s run, one assembly stimulated with a ramping input from `T_stim = 2 s`. |
| `parameters_SST_task_mod.txt`, `parameters_VIP_task_mod.txt` | Sweeps (2,400 lines each). |
| `run_simulation_parallel_SST_task.sh`, `run_simulation_parallel_VIP_task.sh` | Batch launchers (Linux; resolve their own paths, run from anywhere). |
| `tasks_analysis_jl.ipynb` | Julia analysis: per-trial assembly activation; variability of the non-familiar groups. |
| `decoder_analysis.ipynb` | Python (`metastability` kernel): stimulus-identity decoding over time, latency to criterion. |
| `utils_decoder.py` | Decoding library used by the notebook (LDA / QDA / SVM / Euclidean-distance classifiers, k-fold CV, shuffles). |

### Parameter-file columns (9 fields)

Columns 1–7 are identical to Fig2 (`zz, re, rp, rs, rv, xx, SST_hebb`), plus:

| Col | Name | Meaning |
|---|---|---|
| 8 | `stimuli_type` | which assembly to stimulate (1-indexed). 1–15 are the trained assemblies; **16–20 select "non-familiar" groups of background E cells** (output filenames switch to a `_from_active_outside_` prefix). |
| 9 | `target_mod` | output subfolder, **`rs` or `rv`** — outputs land in `<saving_directory>/rs/` or `.../rv/`. |

Shipped modulation amplitudes are `{0.0, 0.35}` on SST (`rs`) or VIP (`rv`).
The stimulated assembly receives a ramping external input on all of its members.

### Running

Edit the `BASE_DATA` line at the bottom of the script (one line; output
subfolders are created automatically). One line per run:

```
julia modulation_start_bash_latency.jl "3, 0.0, 0.0, 0.0, 0.35, 1, true, 4, rv"
```

### Outputs and analysis

Per run: `frozen_spikes_from_active[_outside]_*.jld` (spikes) and
`frozen_spikes_python..._stimuli_<k>.npy` (a raster slice around the stimulus, for
Python), plus `parameters/parameters*.jld`. `tasks_analysis_jl.ipynb` quantifies
assembly activation per trial; `decoder_analysis.ipynb` stacks the `.npy` rasters
across stimuli and replicates and computes decoding accuracy over time and
decoding latency. (Rasters produced by pre-cleanup runs were named
`...stimuli_<k>.jld.npy`; the notebook now loads the `...stimuli_<k>.npy` names
the script writes — rename any old files once if re-analyzing them.)

## `learning_task/`

| File | Role |
|---|---|
| `modulation_start_bash_learning_rearranging.jl` | Plasticity on: re-stimulates the 15 *existing* assemblies (60 trials each) so their weights can reorganize. |
| `parameters_VIP_task_learning_rearranging.txt` | Sweep (8 fields: `zz, re, rp, rs, rv, xx, SST_hebb, target_mod`), `rv ∈ {0.0, 0.35}`, `target_mod = rv`. |
| `run_simulation_parallel_VIP_learning_rearranging.sh` | Batch launcher. |
| `learning_analysis_jl.ipynb` | Julia analysis: weight evolution of the assemblies, weight-matrix snapshots. |
| `learning_plots.ipynb` | Python (`allen` kernel): publication plots of the weight evolution. |

The script saves weight snapshots every 20,000 ms during learning (prefix
`weights_learning_shortstim_rearranging*`) alongside spikes
(`frozen_spikes_learning_shortstim_rearranging*`), into
`<saving_directory>/<target_mod>/`; the analysis notebook loads the same prefixes.

Requirements and path conventions: root `README.md`. Known issues:
`../KNOWN_ISSUES.md`, Fig3 section.
