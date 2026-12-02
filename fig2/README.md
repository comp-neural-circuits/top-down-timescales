# fig2 — network training

Trains the 4-population recurrent spiking network (E, PV, SST, VIP) from scratch
to a clustered, plastic steady state, and produces the training figure (Fig. 2).
**Every simulation in `fig3_4/` and `fig7/` starts from weight snapshots
produced here** (`fig5/` has its own mixed-plasticity training).

## Contents

| File | Role |
|---|---|
| `training_final.jl` | The training simulation (DisNet or InhNet variant). |
| `training_analysis.ipynb` | Julia notebook: training rasters, assembly weight evolution, SST→E weight bimodality (supplementary figure panels). |
| `training_analysis_py.ipynb` | Python (`allen` kernel): connectivity matrix and weight histograms (E→E, PV→E, SST→E) from the `weights_single*` snapshots. |

## The network in brief

5,000 neurons (4,000 E, 500 PV, 250 SST, 250 VIP), 10 % connection probability
between all populations. 15 assemblies of 200 E cells are carved out of 75 % of
the E population (the remaining 1,000 E cells stay unassigned "background").
Training runs 800,000 ms of simulated time with repeated assembly stimulation
(18 trials of 1 s stimulation + 1 s gap per assembly). Plasticity: triplet STDP on
E→E, symmetric inhibitory STDP on PV→E; VIP synapses are static.

The `network_type` argument of `sim(...)` selects the paper's two variants:

| `network_type` | SST→E plasticity | Filename suffix |
|---|---|---|
| `"DisNet"` | Hebbian STDP | `_disnet_` |
| `"InhNet"` | none (static) | `_inhnet_` |

The suffix propagates into every downstream filename — a DisNet/InhNet mismatch
between training and modulation runs is the usual cause of load errors in
fig3_4/fig7.

## How to run

Edit the `BASE_DATA` line at the bottom of the file to set where outputs go
(the `parameters/` subfolder is created automatically), then run one training
per invocation:

```
julia --project=.. training_final.jl DisNet 1
julia --project=.. training_final.jl InhNet 1
```

(Equivalently, uncomment the `sim("DisNet", <seed>, saving_directory)` examples
at the bottom and run `julia --project=.. training_final.jl` with no arguments.)

One training run takes on the order of hours on a workstation.

## Outputs

Written to `saving_directory`, with `<name>` = `_disnet_`/`_inhnet_` and `<seed>`
the integer seed:

| File | Contents |
|---|---|
| `weights<name><seed>.jld` | Full weight-matrix history: a snapshot at 1 ms and then every 10,000 ms. |
| `weights_single<name><seed>.jld` | Just two snapshots, keys `"1"` and `"570000"` — **this is the file all downstream modulation scripts load** (`weight_time = 570_000` ms). |
| `spikes<name><seed>.jld` | Spike times from the training run. |
| `parameters/produced_parameters<name><seed>.jld` | Dynamic state (membrane potentials, currents, STDP traces) at each snapshot time — lets a modulation run resume the network mid-trajectory. |
| `parameters/input_parameters<name><seed>.jld` | The full input-parameter dictionary, read back by every downstream `parameters_mod(...)`. |

All `.jld` files are HDF5 and can also be opened from Python with `h5py`.

## Post-processing

`training_analysis.ipynb` (Julia kernel) plots training rasters, per-assembly
weight time courses (E→E, PV→E, SST→E), and the bimodality of the trained SST→E
weight distribution (Gaussian-mixture fit). Note it `include`s
`../fig3_4/modulation_start_bash_final.jl` for shared loading code. As shipped it
loads DisNet seed 1; the mixture fit in its last cell is defined for DisNet only
(InhNet's SST→E weights are all equal).
`training_analysis_py.ipynb` plots the connectivity matrix and the weight
histograms of the two networks (seed 1).

Requirements and path conventions: see the root `README.md`.
