# fig3_4 — modulation of spontaneous metastable activity

Takes a pretrained network (from `../fig2/`), applies a sustained
input-rate modulation to exactly one cell type (E, PV, SST, or VIP), records
300 s of spontaneous activity, and measures how the metastable assembly dynamics
change: dwell-time distributions of assembly on/off states, firing rates, and
intrinsic timescales. The folder also contains the mean-field
theory (`mean_field_matlab/`), the analytical counterpart of these simulations.

## Contents

| File | Role |
|---|---|
| `modulation_start_bash_final.jl` | The modulation simulation (one run = one parameter line). |
| `parameters_SST_standard_mod.txt`, `parameters_VIP_standard_mod.txt` | Parameter sweeps (one simulation per line). |
| `run_simulation_parallel_SST.sh`, `run_simulation_parallel_VIP.sh` | Batch launchers: one background Julia process per parameter line, RAM-gated (Linux only). |
| `modulation_analysis_jl.ipynb` | Julia analysis: dwell times, rates, autocorrelations. |
| `modulation_plotting_py.ipynb` | Python (`allen` kernel): publication figures from the Julia analysis outputs. |
| `raster_plotting.jl` | Standalone script rendering one publication-quality raster. |
| `mean_field_matlab/` | Mean-field theory (MATLAB) — see the section at the bottom. |

## Inputs

Trained snapshots from `../fig2/` at `weight_time = 570_000` ms:
`weights_single<name><seed>.jld`, `parameters/produced_parameters<name><seed>.jld`,
`parameters/input_parameters<name><seed>.jld`, where `<name>` is `_disnet_` or
`_inhnet_`.

## How to run

First edit the `BASE_DATA` line at the bottom of
`modulation_start_bash_final.jl` (see "Path configuration" in the root
`README.md`); output directories are created automatically.

Single simulation — the argument is one line of a parameter file:

```
julia --project=.. modulation_start_bash_final.jl "1, 0.0, 0.0, 0.18, 0.0, 1, true"
```

Full sweep (Linux only; the launcher resolves its own paths and runs from
anywhere):

```
bash run_simulation_parallel_SST.sh
bash run_simulation_parallel_VIP.sh
```

Run **both** sweeps: the SST file contains no zero-modulation rows; the analysis
takes its baseline (`rs = 0`) from the VIP file's `rv = 0` rows, which produce
identically named output files.

### Parameter-file columns (7 comma-separated fields)

| Col | Name | Meaning |
|---|---|---|
| 1 | `zz` | trained-network seed (selects `weights_single*<zz>.jld`) |
| 2–5 | `re, rp, rs, rv` | modulation amplitude for E / PV / SST / VIP; exactly one is non-zero, and its sign sets the direction of the rate change |
| 6 | `xx` | replicate index (goes into the output filename) |
| 7 | `SST_hebb` | `true` → DisNet weights, `false` → InhNet weights |

Shipped values: SST sweep `rs ∈ {0.18, 0.35}`, seeds {1, 2, 4, 5}; VIP sweep
`rv ∈ {0, 0.18, 0.35}`, seeds 1–5. Both files hold 10 replicates for each of DisNet
and InhNet and are written by `../parameters_generator.ipynb`.

The modulation is a *quenched* per-neuron offset: each neuron of the target
population gets a fixed offset to its external Poisson input rate, drawn once from
a Gaussian with width `r × j0 × r_ext` (where `j0` is that population's external
synaptic weight).

## Outputs

Per run, into `saving_directory`:

- `frozen_spikes_<xx>_<r_str><name>.jld` — spike times (plasticity frozen, 300 s);
- `parameters/parameters_<xx>_<r_str><name>.jld` — the parameter dictionary of the run.

`<r_str>` encodes the four amplitudes with dots stripped, e.g. `rs = 0.18` →
`00_00_018_00`.

## Analysis

1. `modulation_analysis_jl.ipynb` (Julia) — computes and saves into `results/`:
   assembly dwell-time statistics (`assembly_times_*.jld/.json`, pooled and
   per-trial), mean firing rates, and binned spike autocorrelations
   (`autocorrelations*.h5`, 30 ms bins, 1 s max lag) for the timescale panels.
2. `modulation_plotting_py.ipynb` (Python) — reads the `.json` and `.h5` files and
   renders the figure panels, fitting exponential timescales with
   `../fig1_6/fit_utils.py`.
3. `raster_plotting.jl` — loads one run and writes a color-coded raster
   (`.png`/`.svg`) into `results/`, which must already exist; edit the `name`, `xx`
   and `st`/`en` time-window lines in the second half of the script.

---

## Mean-field theory (`mean_field_matlab/`)

Amit–Brunel-style mean-field analysis of the DisNet and InhNet networks: scans
fixed points versus intra-assembly coupling `J+`, classifies their stability, and
builds effective two-cluster potential-well landscapes under E ("Pyr"), PV, SST,
or VIP modulation. It is self-contained: MATLAB 2025b with the Signal Processing
Toolbox (used to smooth the potential-well paths when plotting), no trained weights
or Julia dependency.

### Entry point

Open MATLAB **with the working directory set to `fig3_4/mean_field_matlab/`** (all
paths are relative — launching elsewhere silently creates a new `DATA/` tree), then
run `MFT_VIP.m`:

```
matlab -batch "run('MFT_VIP.m')"
```

Settings near the top of `MFT_VIP.m`:

- `RUNMFT`, `RUN`, `PLOTMFT` — set all three to `1` on a first run (`RUNMFT` is the
  expensive fixed-point scan; on re-runs set it to `0` to reuse cached `DATA/`).
- `Opt` — `'DisNet'`, `'InhNet'`, `'DisNet_v2'` or `'InhNet_v2'` (parameter sets
  defined in `create_params.m`); **as shipped, `'DisNet_v2'` is active** and the
  other three are commented out.
- `cue.cue_option` (`'Pyr' | 'SST' | 'PV' | 'VIP'`) — which population the cue
  drives; `cue.cue_stat` — `'mean'` (shift of mean input) or `'gaussian'`
  (quenched-variance perturbation; qualitatively different results).
- `cueset`, `Jzero`/`Jstop`/`Jplus`/`JplusLow` — cue amplitudes and `J+` scan
  range (different defaults per `Opt`).
- `nbins_grid = [50 50]` — grid for the potential-well computation (quadratic
  cost).

### Layout

Top-level scripts (`MFT_VIP.m` → `MFT_run.m` → `MFTGainModulation_main.m`) drive
the helpers in the `+aux/` package (parameter definitions, fixed-point solver,
rate-vs-`J+` scans, effective two-cluster reduction, potential-well construction
and plotting), supported by three helper classes: `auxMFT.m` (file naming and
I/O), `pltMFT.m` (plot helpers), and `utils.m` (misc utilities).
`create_params.m` builds the network-parameter file
`DATA/params<hostname>MFT.mat` automatically per machine. `IntAuxPhi_vec` is a C
MEX kernel; precompiled binaries ship for Linux, Intel/Apple-Silicon macOS, and
Windows — on other platforms recompile with
`mex +aux/IntAuxPhi_vec.c -outdir +aux/`.

### Outputs

Results and figures are written under `DATA/Results/<Opt>/MFT/` (a run log path is
printed at the start of each run). **`DATA/` is not shipped**: the first run creates
it, so that run needs `RUNMFT`, `RUN` and `PLOTMFT` all set to `1`. Later runs with
`RUNMFT=0` or `RUN=0` reuse what a full run left there.
