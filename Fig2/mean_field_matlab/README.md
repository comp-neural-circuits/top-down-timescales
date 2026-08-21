# mean_field_matlab — mean-field theory of 4-population metastable networks

## Purpose

Amit–Brunel-style mean-field analysis of the DisNet and InhNet 4-population networks: scans fixed points while varying the intra-cluster coupling `J+`, classifies them by stability, then builds effective 2-cluster potential-well landscapes under VIP / SST / PV / Pyr cue modulations. This is the analytical counterpart to the Julia spiking simulations — it's where the mean firing rates, critical couplings, and gain-modulation signatures come from.

## How this fits

- **Analytical backbone of the whole paper.** The DisNet/InhNet distinction here mirrors exactly the `SST_hebb=true/false` switch in `fig_supp_training/` and the `_disnet_`/`_inhnet_` suffix propagated through Fig2/Fig3. Results here (critical `J+`, potential wells, bifurcation locations) are what the Julia numerical sims are meant to corroborate.
- **Modulations match the spiking code.** `cue.cue_option ∈ {'Pyr','SST','PV','VIP'}` is the MFT counterpart to Fig2's `re/rp/rs/rv` OU modulations. If a spiking result contradicts the MFT here (or vice-versa), one of the two is wrong — they're meant to agree on the bifurcation structure.
- **Fig5 mixed networks in MFT language.** The binary DisNet/InhNet here represents the `percentage_dis_inh = 1` and `= 0` endpoints of Fig5's mixture. There is no MFT for intermediate mixtures in this folder.
- **Independent of `fig_supp_training/`.** Pure MATLAB — no trained weight snapshots needed, no Julia dependency.
- **Independent of Fig5/Fig6.** Those are simulation/data-analysis folders; nothing here consumes their outputs or vice-versa.

## Inputs

None. The MFT is self-contained; all network parameters (population sizes, connection probabilities, synaptic strengths) are built by `create_params.m` and `+aux/In_Parameters_InhType.m` when `MFTGainModulation_main` runs its preamble.

## Entry point

`MFT_VIP.m`. Two things to set near the top:

| Line | Setting | Options |
|---|---|---|
| 8–10 | `RUNMFT`, `RUN`, `PLOTMFT` | Set all three to `1` on first run. `RUNMFT` does the fixed-point scan, `RUN` builds the potential wells, `PLOTMFT` renders figures. |
| 15–16 | `Opt` | `'DisNet'` or `'InhNet'`. Comment/uncomment the line you don't want. |

Other knobs in `MFT_VIP.m`:

- `cue.cue_option` — which population the cue drives (`'Pyr'`, `'SST'`, `'PV'`, `'VIP'`). Line 20.
- `cue.cue_stat` — `'mean'` (shift mean afferent current) or `'gaussian'` (quenched-variance increase, Mazzucato et al. 2019). Line 21.
- `cueset` — vector of cue amplitudes to sweep. Lines 28 / 33, different ranges per `Opt`.
- `Jzero`, `Jstop`, `Jplus`, `JplusLow` — `J+` scan range and reference values; these differ for DisNet vs InhNet (lines 26–27 / 31–32).
- `nbins_grid = [50 50]` — 2D grid resolution for the effective MFT potential-well calculation. Runtime scales quadratically.

Run by opening the file in MATLAB and hitting Run, or from the command line:

```
matlab -batch "run('MFT_VIP.m')"
```

## Code layout

### Top level

| File | Role |
|---|---|
| `MFT_VIP.m` | User entry; sets options and dispatches. |
| `MFT_run.m` | Loops `MFTGainModulation_main` over the cue set under the requested flags. |
| `MFTGainModulation_main.m` | Orchestrator — finds fixed-point thresholds, tests stability, scans bifurcation in `J+`. |
| `auxMFT.m` | File-naming + I/O helpers used throughout. |
| `create_params.m` | Builds the struct of population/synapse parameters consumed by the `+aux` helpers. |
| `utils.m` | Misc mathematical utilities. |
| `pltMFT.m` | Plot helpers (colors, axes, labels). |

### `+aux/` package (invoked as `aux.<name>`)

| File | Role |
|---|---|
| `MFT_preamble.m` | Loads parameters, sets flags, initialises state. |
| `In_Parameters_InhType.m`, `In_Param_4pop_InhType.m` | Default parameter sets for the 4-population networks. |
| `fun_Fix_Threshold_InhType.m` | Threshold / fixed-point solver. |
| `RATE_VS_Jfun.m`, `RATE_VS_Jfun_ALL.m` | Rate-vs-`J+` evaluation. |
| `MFT_RATE_eff.m` | Effective MFT for 2-cluster reduction. |
| `MFT_fun_amitmascaro_run_Stim_quench.m` | Builds the potential-well landscape (Amit–Mascaro-style). |
| `MFT_fun_amitmascaro_plot_Stim.m` | Potential-well plots. |
| `MFT_fun_rate_changes.m` | Linear-response rate-change plots. |
| `MFTGainModulation_plot.m` | Bifurcation-diagram plots. |
| `IntAuxPhi_vec.c` + `IntAuxPhi_vec.mex*` | C MEX file (precompiled binaries for `maci64`, `maca64`, `a64`, `w64`) for the population-response integral. |

## Outputs

Writes figure files and `DATA/` mat-files under the MATLAB working directory (see `auxMFT.File_Info_MFT` for the naming scheme). The exact paths depend on how MATLAB is launched; check the log file printed by `diary(Files.Log)` at `MFTGainModulation_main.m:26` for the current run's output locations.

## Requirements

- MATLAB 2025b (per root `README.md`).
- Precompiled MEX for `IntAuxPhi_vec` is present for Linux (`.mexa64`), Apple Silicon (`.mexmaca64`), Intel Mac (`.mexmaci64`), Windows (`.mexw64`). On any other platform, recompile: `mex +aux/IntAuxPhi_vec.c -outdir +aux/`.

## Gotchas

- `RUNMFT` (bifurcation scan) is the expensive pass; set it to `0` on re-runs once `DATA/*.mat` is cached, and just flip `PLOTMFT=1`.
- `nbins_grid = [50 50]` is a quadratic cost — bump to `[100 100]` only when necessary.
- `cue.cue_value` is set *inside* the `for i_c=1:numel(cueset{1})` loops in `MFT_run.m`; if you want to rerun a single cue value, edit `cueset` rather than skipping the loop.
- The `'gaussian'` cue variant uses quenched-variance perturbation (Mazzucato et al. 2019); this gives qualitatively different results from `'mean'` — pick deliberately.
