# fig7 — assembly learning under modulation

One analysis on top of the pretrained networks (it loads the
`../fig2/` snapshots at `weight_time = 570_000` ms):

**Assembly learning** (`learning_task/`) — with plasticity switched back on,
can the network rearrange its existing assemblies, and how does VIP modulation
change that?

## `learning_task/`

| File | Role |
|---|---|
| `modulation_start_bash_learning_rearranging.jl` | Plasticity on: the assembly neurons are reshuffled into 15 new groups (one shuffle per replicate, seeded by `xx`), and each group is stimulated 240 times (200 ms on, 400 ms gap) so the weights can reorganize. |
| `parameters_VIP_task_learning_rearranging.txt` | Sweep (8 fields: `zz, re, rp, rs, rv, xx, SST_hebb, target_mod`), `rv ∈ {0.0, 0.35}`, `target_mod = rv`. Written by `../parameters_generator.ipynb`. |
| `run_simulation_parallel_VIP_learning_rearranging.sh` | Batch launcher (Linux only). |
| `learning_analysis_jl.ipynb` | Julia analysis: weight evolution of the assemblies, weight-matrix snapshots, firing rates in the gaps between stimulations. |
| `learning_plots.ipynb` | Python (`allen` kernel): publication plots of the weight evolution. |

### Running

Edit the `BASE_DATA` line near the top of the script (one line; output
subfolders are created automatically). One line per run:

```
julia --project=../.. modulation_start_bash_learning_rearranging.jl "2, 0.0, 0.0, 0.0, 0.35, 1, true, rv"
```

A full run simulates about 2,170 s (15 groups × 240 trials × 600 ms, plus 10 s of
spontaneous activity at the end).

### Outputs

The script saves weight snapshots every 20,000 ms during learning (prefix
`weights_learning_shortstim_rearranging*`) alongside spikes
(`frozen_spikes_learning_shortstim_rearranging*`), into
`<saving_directory>/<target_mod>/`; the analysis notebook loads the same prefixes.
Spikes are recorded only while no stimulation is on (the gaps between
stimulations and the final spontaneous period).

The analysis notebook writes its result files and figures next to the simulation
outputs (`rearranging/` and `rearranging/plots/`); the `plots/` folder must exist.

Requirements and path conventions: root `README.md`.
