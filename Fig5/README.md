# Fig5 — heterogeneous SST plasticity (mixed networks)

Generalizes the binary DisNet/InhNet switch into a continuous mixture:
`percentage_dis_inh` sets the fraction of the SST population whose SST→E synapses
are plastic (Hebbian STDP); the rest stay static. The split is motivated by
MICrONS connectome evidence that Martinotti-like (MC) and basket-like (BC) SST
subtypes show distinct synaptic-strength distributions onto L2/3 pyramidal
cells. Mixed networks are trained here (not in
`../fig_supp_training/`), then probed with the same spontaneous-modulation, task,
and learning protocols as Fig2/Fig3 — with the extra knob `plastic_group`, which
restricts the SST modulation to one subgroup:

| `plastic_group` | SST cells modulated |
|---|---|
| 0 | the whole SST population |
| 1 | only the plastic (MC-like) subgroup |
| 2 | only the static (BC-like) subgroup |

## Contents

| File / folder | Role |
|---|---|
| `training_mixed_final.jl` | Trains a mixed network for a given `percentage_dis_inh` and seed. |
| `modulation_start_bash_mixed_final.jl` | Spontaneous-modulation simulation (300 s, plasticity frozen). |
| `parameters_SST_standard_mod_mixed.txt`, `parameters_VIP_standard_mod_mixed.txt` | Spontaneous sweeps. |
| `run_simulation_parallel_SST_mixed.sh`, `run_simulation_parallel_VIP_mixed.sh` | Batch launchers (Linux). |
| `training_analysis_mixed.ipynb` | Julia: training rasters, weight evolution, SST→E bimodality. |
| `modulation_analysis_mixed_jl.ipynb` | Julia: dwell times, rates, autocorrelations, per-SST-cell effect analyses. |
| `modulation_plotting_mixed_py.ipynb` | Python (`allen` kernel): publication figures. |
| `decoder_task/` | Stimulus-decoding pipeline on mixed networks. |
| `learning_task/` | Assembly learning on mixed networks. |

## Training

Run `julia training_mixed_final.jl <percentage_dis_inh> <seed>` (the
`BASE_DATA` line at the bottom of the file sets where outputs go; the
`parameters/` subfolder is created automatically). Commented
`sim(percentage_dis_inh, seed, saving_directory)` examples at the bottom cover
`percentage_dis_inh ∈ {0.25, 0.5, 0.75}`. The
plastic SST subgroup is the first `Ns × percentage_dis_inh` SST indices; any
fraction is valid.

Outputs mirror `../fig_supp_training/` with `<pct> = 100 × percentage_dis_inh`:
`weights_mixed_<pct>_mixed_<seed>.jld` (full history),
`weights_mixed_single_mixed_<pct>_mixed_<seed>.jld` (keys `"1"`/`"570000"` — what
the modulation scripts load), `spikes_mixed_*`, and
`parameters/{produced,input}_parameters_mixed_*`.

## Spontaneous modulation

Same protocol as Fig2 (quenched per-neuron input offset, 300 s, plasticity
frozen, `weight_time = 570_000`), driven by 8-field parameter lines:

`zz, re, rp, rs, rv, xx, percentage_dis_inh, plastic_group`

Shipped values — SST sweep: seeds {1, 2, 4, 5}, `rs ∈ {0, 0.18, 0.35}`,
`percentage_dis_inh ∈ {0.25, 0.5, 0.75}`, `plastic_group ∈ {0, 1, 2}`; VIP sweep:
same seeds and fractions, `rv ∈ {0, 0.18, 0.35}`, `plastic_group = 0`.

```
julia modulation_start_bash_mixed_final.jl "1, 0.0, 0.0, 0.18, 0.0, 1, 0.5, 1"
bash run_simulation_parallel_SST_mixed.sh    # full sweep (runs from anywhere)
```

Outputs: `frozen_spikes_early_mixed_<pct>_<xx>_<r_str>_mixed_<plastic_group>.jld`
plus a matching `parameters/parameters_early_mixed_*.jld`.

**Analysis:** `modulation_analysis_mixed_jl.ipynb` writes into `results/` the
assembly dwell-time files (`assembly_times_mixed_*.json`), autocorrelation HDF5
files for the timescale panels, mean-rate CSVs, and the per-SST-cell effect
tables (each SST cell's influence on other cells' rates and on a sliding
intrinsic-timescale proxy — the model analog of the Fig6 real-data analysis).
`modulation_plotting_mixed_py.ipynb` renders the figure panels from those files
(it also reads the Fig2 InhNet/DisNet autocorrelations as the
`percentage_dis_inh = 0/1` endpoints, and imports `../Fig6/fit_utils.py`).

## `decoder_task/` — stimulus decoding

Mixed-network version of `../Fig3/decoder_task/`:
`modulation_start_bash_mixed_latency.jl` stimulates one assembly
(`weight_time = 570_000`) and saves both `.jld` spikes and a `.npy` raster for the
Python decoder, into `<saving_directory>/<target_mod>/` with `target_mod ∈ {rs, rv}`.
Parameter lines (`parameters_SST_task_mod_mixed.txt`,
`parameters_VIP_task_mod_mixed.txt`, launched by
`run_simulation_parallel_{SST,VIP}_mixed_task.sh`) have 10 fields: the 8
spontaneous fields plus `stimuli_type` (assembly index; values above the 15
trained assemblies select non-familiar background groups) and `target_mod`.
Shipped sweeps use seed 3,
`percentage_dis_inh ∈ {0.25, 0.5, 0.75}` (the same value set as the spontaneous
sweeps), amplitudes {0, 0.35}. The SST sweep has 7,200 lines — see
`../KNOWN_ISSUES.md` before launching it wholesale.

Analysis: `decoder_task/tasks_analysis_jl_mixed.ipynb` (assembly activation per
trial), then `decoder_task/decoder_analysis_mixed.ipynb` (decoding accuracy and
latency to criterion across `plastic_group` conditions; imports
`../Fig3/decoder_task/utils_decoder.py`).

## `learning_task/` — learning on mixed networks

Mixed-network version of `../Fig3/learning_task/`, at
`percentage_dis_inh = 0.5`, SST modulation (`target_mod = rs`),
`plastic_group ∈ {0, 1, 2}`:

- `modulation_start_bash_learning_rearranging.jl` — **reshuffles the membership
  of the existing assemblies** and re-trains on the shuffled layout (240 trials
  each), to test whether modulation helps re-forming structure. Output prefix
  `*_learning_rearranging_mixed_*`, written into a `rearranging/` subfolder.

Sweep: `parameters_SST_task_learning_rearranging.txt` (9 fields — the 8
spontaneous fields plus `target_mod`), launched by
`run_simulation_parallel_SST_learning_rearranging.sh`.

`learning_analysis_jl.ipynb` computes weight-evolution curves (baseline vs
modulated, original vs reshuffled assembly ordering) and weight-matrix snapshots;
`learning_plots.ipynb` (Python) makes the final plots.

Requirements and path conventions: root `README.md`. Known issues:
`../KNOWN_ISSUES.md`, Fig5 section.
