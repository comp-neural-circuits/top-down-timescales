# fig1_6 — optogenetic SST activation in V1: up/down responders and model controls

Real-data analysis plus model controls. In Allen Institute Visual Coding
Neuropixels sessions, ~1 s optogenetic activation of SST interneurons splits V1
excitatory units into significant "up" and "down" responders. This folder asks:
is that split real and mouse-specific (vs a layer artifact, a locomotion or
visual-light artifact, or generic to any interneuron — PV serves as the
specificity control)? And does the model's InhNet→DisNet axis
(`percentage_dis_inh`, fig5/fig3_4) reproduce both the up/down split and its
relationship to intrinsic-timescale changes?

## Contents

| File / folder | Role |
|---|---|
| `control.json` | Central config for the notebooks: every threshold, split, bootstrap setting, example-unit ID, and data path, plus an `extraction` section mapping each data product to the script that made it. |
| `fit_utils.py` | Timescale fitting: z-scored spike-count autocorrelation + exponential-decay fit (`comp_cc`, `exp_decay`, `process_condition`). A byte-identical copy sits in `extraction/real_data/`. |
| `opto_e_response_analysis_final.ipynb` | The real-data analysis (Allen ecephys). |
| `model_frac_up_control.ipynb` | The model-side control (fig5 mixed networks + fig3_4 endpoints). |
| `optotagging.ipynb` | Visualizes the optotagging step from the raw Allen sessions and builds the all-visual-areas E-unit table `opto_e_response_all_vis_units.csv`, which the last section of `opto_e_response_analysis_final.ipynb` reads. |
| `extraction/real_data/` | Scripts producing every real-data product the notebooks read. |
| `extraction/model/` | Scripts reducing existing fig3_4/fig5 simulations to windowed rates and autocorrelations. |

## Running the notebooks

Requirements: the `allen` conda env (numpy/pandas/scipy/matplotlib/seaborn/h5py +
`allensdk` for the extraction scripts). All data paths live in `control.json`
(`paths` section) and currently point at the lab NAS as mounted on macOS
(`/Volumes/c1n/...`) — edit them for your machine. Run from inside `fig1_6/` (the
notebooks open `control.json` by relative path):

```
jupyter nbconvert --to notebook --execute --inplace opto_e_response_analysis_final.ipynb
jupyter nbconvert --to notebook --execute --inplace model_frac_up_control.ipynb
```

`optotagging.ipynb` is the exception: it opens the raw sessions through the AllenSDK
(manifest path from `extraction/real_data/config.json`) and keeps all 12 SST sessions
in memory, so it needs far more RAM than the other two. Run it before the last
section of `opto_e_response_analysis_final.ipynb` if
`opto_e_response_all_vis_units.csv` does not exist yet.

`model_frac_up_control.ipynb` curve-fits a few hundred thousand per-neuron
autocorrelations in parallel and takes several minutes; the rest is fast. One
thing is *not* in `control.json`: each notebook's figure `saving_directory`
(hardcoded in its first cell — create or edit it).

## `opto_e_response_analysis_final.ipynb` — what it does, in order

1. **Load** per-unit before/during firing rates around the ~1 s SST optogenetic
   trials (paired Wilcoxon test, computed by
   `extraction/real_data/opto_response/sst/opto_e_response.py`), and label each E
   unit `sig_up` / `sig_down` / `not_sig` at `significance.p_sig`.
2. **Main result** — per-session and per-mouse effect sizes and up/down counts.
3. **PV specificity control** — the same computation for PV activation sessions;
   Fisher tests on the up/down proportions, SST vs PV.
4. **Layer-matched control** — restrict E units to the layers containing the
   tagged SST/PV units (needs `channels_with_layer.pkl`).
5. **Mouse heterogeneity** — chi-square test of the up/down balance across mice
   (SST is heterogeneous; PV is not).
6. **Timescale link** — per mouse, split spontaneous-activity windows by SST
   population rate or pupil percentile and compute the population-median-τ change
   (`delta_pop_tau`), from the sliding-window fits of
   `phase2_timescales.py` / `fragmented_phase2.py`; test whether up- vs
   down-dominant mice show opposite-signed effects. Sessions with ≥ 98 % time
   moving (`locomotion.locomotion_flag_thr`) can be excluded.
7. **Locomotion / pupil traces** per mouse.
8. **Methods illustration** — real stimulus timeline, schematic
   raised-cosine / fast-pulses waveforms, and raster/PSTH of three example units
   of one session: the down and not-significant units are fixed in
   `control.json` (`example_units`), the up unit is chosen at run time among that
   session's significantly activated units after excluding short-latency
   responders (`example_units.up_selection`).
9. **`frac_up` from all V1 E units** — repeats the timescale link with the table
   written by `optotagging.ipynb`.

The flash negative control
(`extraction/real_data/opto_response/flash/fetch_flash_response.py`) still exists,
but the notebook no longer analyses it.

Several alternative-variant cells (SST-rate-split, flash-excluded, layer-2/3-only
panels) are retained but commented out; the live path is the pupil-covariate
version.

## `model_frac_up_control.ipynb` — what it does, in order

1. **`frac_up` in the model** — from windowed E-neuron rates of the fig5 mixed
   simulations (`percentage_dis_inh ∈ {25, 50, 75} %`), baseline vs SST-driven:
   per-neuron Mann-Whitney U (unpaired — the conditions are separate runs) gives
   the same `sig_up`/`sig_down` labels as the real data.
2. **Full axis** — adds the fig3_4 pure endpoints (InhNet = 0 %, DisNet = 100 %).
   `frac_up` decreases monotonically along the axis.
3. **ΔTau** — per-neuron timescales fit (with `fit_utils`) from the whole-run
   autocorrelations already extracted for fig5/fig3_4, OFF vs ON, with R²/amplitude/
   rate quality gates and paired-neuron matching.
4. **Cross-modality check** — the same ΔTau computation under VIP drive; because
   VIP disinhibits via SST, the `frac_up`-vs-ΔTau relationship flips sign.

## `extraction/real_data/` — from raw Allen data to the notebook inputs

Everything reads the Allen Visual Coding Neuropixels dataset through
`allensdk`'s `EcephysProjectCache` (first use downloads to the `manifest` path
set in the config files). Shared code and configuration: `common.py` (session
selection, optotagging, bout analysis; identical copies ship next to each script
group that uses it), `fit_utils.py`, and six config files — `config.json`
(SST sessions), `config_pv.json` and `config_pv_factor2.json` (PV sessions),
`config_vip.json` (VIP sessions), `config_fragmented.json` and
`config_fragmented_vip.json` (fragmented-recording rescue). Stage order, per session:

1. **`phase0_optotagging.py --session_idx N`** — identifies Cre+ units from the
   short optotagging pulses (`optotagging.factor_evoked = 3`); SST sessions use
   `config.json`, PV sessions `--config config_pv.json`. Writes
   `cre_units_factor3_sess_<id>.pkl`.
2. **`phase2_timescales.py --session_idx N`** — the sliding-window timescale fit:
   120 s windows stepped by 2 s over the longest spontaneous block, 30 ms bins,
   exponential fit of each unit's autocorrelation out to 1 s (engine:
   `sliding_timescale_locomotion.py` + `fit_utils.py`). For the six sessions whose
   spontaneous activity is fragmented into short epochs, use
   **`fragmented_phase2.py --sess_id <id> --save_dir <dir>`** instead (same outputs,
   per-epoch windows; reads `config_fragmented.json` by default). Writes `phase2_sliding_tau_sess_<id>.pkl` and
   `phase2_sliding_sst_sess_<id>.pkl`.
3. **`compute_channel_layers.py`** — one-off: maps recording channels to cortical
   layers using the CCF annotation volume (cluster-only input data; see the
   docstring; paths via `--channels_csv`, `--annotation_dir`, `--out_path`). Writes
   `channels_with_layer.pkl`.
4. **`opto_response/sst/opto_e_response.py --sess_id <id> --save_dir <dir>`** (and
   the `pv/` and `vip/` equivalents) — the paired before/during Wilcoxon test around the ~1 s opto
   trials: the source of every `sig_up`/`sig_down` label. The per-folder
   `config.json` points `cre_units_dir` at step 1's output directory
   (`--cre_units_dir` overrides it). `opto_response/flash/fetch_flash_response.py` is the
   same test on the `flashes` visual stimulus (negative control).
5. **Covariate fetchers** — `fetch_pupil.py` (per-window pupil diameter, aligned
   to step 2's windows), `fetch_pupil_raw.py` / `fetch_running_speed_raw.py`
   (unwindowed traces), `fetch_example_units_raster.py` (spike times for the
   methods panel; paths via `--manifest` / `--results_root`, session and units
   are module-level constants). `fetch_pupil_refined.py` is a
   blink-interpolated variant whose output the notebooks do not currently read.

The notebooks read these products from `control.json`'s `paths`; none of the
extraction needs to be re-run if you already have the product files.

## `extraction/model/`

Reduces *existing* fig5/fig3_4 simulation outputs (no new simulations):

- `extract_model_frac_up.jl <pct> <xx>` / `extract_model_frac_up_fig3_4.jl
  <inhnet|disnet> <xx>` — per-E-neuron firing rates in 5 s windows, baseline vs
  driven → `rate_windows_*.csv` (input to notebook step 1–2).
- `extract_model_autocorrelations_fig5.jl <rs|rv> <pct> [plastic_group]` /
  `extract_model_autocorrelations_fig3_4.jl <rs|rv> <inhnet|disnet>` — whole-run
  per-neuron autocorrelations (30 ms bins, 1 s max lag) → `autocorrelations_*.h5`
  (input to notebook steps 3–4). Both refuse to overwrite existing outputs.

The autocorrelation scripts write directly into the fig5/fig3_4 `results/` trees
that `control.json`'s `fig5_autocorrelations` / `fig3_4_autocorrelations` read
(and they skip any output file that already exists, so a re-run cannot clobber
the shipped results).

## Expected results (as configured, `factor_evoked = 3`)

- Real data: the SST up/down balance is mouse-heterogeneous (χ² ≈ 45.1,
  p ≈ 5 × 10⁻⁶; 4 of 12 mice up-dominant); PV is not (χ² ≈ 10.3, p ≈ 0.11).
- Model: `frac_up` decreases monotonically from InhNet to DisNet across the
  `percentage_dis_inh` axis (Spearman ρ ≈ −0.95).
- Model ΔTau vs `frac_up`: strongly positive under direct SST drive
  (r ≈ +0.86), sign-flipped under VIP drive (r ≈ −0.52).
