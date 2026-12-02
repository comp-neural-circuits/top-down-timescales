# Reconstructed, parameterized version of the "Panel .. (timescales)" cell in
# fig5/modulation_analysis_mixed_jl.ipynb -- the script that actually produced
# autocorrelations_mixed_{rs,rv}_{pct}[_{plastic_group}].h5 (already present on the
# NAS; this file documents/reproduces how, it does not need to be re-run for the
# analysis notebooks in this folder to work).
#
# For one (target_folder, percentage_dis_inh[, plastic_group]) config: whole-run
# (not sliding-window) autocorrelation per E+I neuron, per drive condition
# (rs: [0.0, 0.18, 0.35]; rv: [0.0, 0.35]), across all 10 xx repeats. Uses
# StatsBase.autocor (demeaned, lag-0-normalized) -- NOT the same normalization as
# extract_model_sliding_tau.jl's comp_cc, since this script predates that one and
# was written independently; process_condition (fit_utils.py) fits either the same
# way downstream, so the difference only matters if comparing raw ac curves directly
# across the two extraction paths, not for the tau values themselves.
#
# Run:
#   julia --project=../../.. extract_model_autocorrelations_fig5.jl rs 25 0
#   julia --project=../../.. extract_model_autocorrelations_fig5.jl rv 50

using JLD, HDF5, Statistics, StatsBase

# modulation_start_bash_mixed_final.jl runs a `for parameter in ARGS; sim(...); end`
# loop at its own bottom (harmless when included from a notebook, where ARGS is empty
# -- not harmless here, where ARGS carries THIS script's own CLI args and would be
# mis-parsed as simulation parameters). Shield ARGS during the include, restore after.
_my_args = copy(ARGS)
empty!(ARGS)
include(joinpath(@__DIR__, "..", "..", "..", "fig5", "modulation_start_bash_mixed_final.jl"))
append!(ARGS, _my_args)
include(joinpath(@__DIR__, "..", "..", "..", "utils.jl"))

# All simulation data lives under this base directory -- edit this one line to relocate.
# Not `const`: the included simulation script already declares BASE_DATA as a plain global.
BASE_DATA = "/home/ge74coy/mnt/nasgroup/labmembers/fabioveneto/metastability_project_overall/"
const LOADING_DIR_PARAM = BASE_DATA * "Fig5_training/"
const LOADING_DIR = BASE_DATA * "Fig5/"
const SAVING_DIR = BASE_DATA * "Fig5/results/"
mkpath(SAVING_DIR)

const XXX = 10
const BIN_SIZE_MS = 30
const MAX_TIME_LAG_MS = 1000
const NAME = "_mixed_"

function main()
    target_folder = ARGS[1]  # "rs" or "rv"
    percentage_dis_inh = parse(Float64, ARGS[2]) / 100
    plastic_group = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 0

    out_file = SAVING_DIR * "autocorrelations_mixed_$(target_folder)_$(Int(percentage_dis_inh*100))" *
               (target_folder == "rv" ? "" : "_$(plastic_group)") * ".h5"
    if isfile(out_file)
        println("skip (exists, not overwriting): ", out_file)
        return
    end

    param = parameters_mod_mixed(percentage_dis_inh, 1, LOADING_DIR_PARAM)
    Ncells = param["Ncells"]
    Tmod = param["T_modulation"]
    Toff = param["T_off"]
    n_steps = Toff - Tmod + 1
    max_lag_bins = round(Int, MAX_TIME_LAG_MS / BIN_SIZE_MS)

    re, rp = 0.0, 0.0
    if target_folder == "rv"
        rs = 0.0
        drive_values = [0.0, 0.35]
    else
        rv = 0.0
        drive_values = [0.0, 0.18, 0.35]
    end

    ac = zeros(max_lag_bins + 1, Ncells, length(drive_values), XXX)
    rate = zeros(Ncells, length(drive_values), XXX)

    println("Starting...")
    for xx in 1:XXX
        for (i, drive) in enumerate(drive_values)
            rs_i = target_folder == "rv" ? rs : drive
            rv_i = target_folder == "rv" ? drive : rv
            r_str = replace("$(re)_$(rp)_$(rs_i)_$(rv_i)", "." => "")
            spike_file = LOADING_DIR * "frozen_spikes_early_mixed_$(Int(percentage_dis_inh*100))_$(xx)_" * r_str * NAME * "$(plastic_group).jld"
            spikes = raw_to_spikes(spike_file, Ncells)
            binned = bin_spikes(spikes; bin_size_ms=BIN_SIZE_MS, t_start=Tmod, t_stop=Toff)
            for k in 1:Ncells
                ac[:, k, i, xx] = autocor(binned[k, :], collect(0:max_lag_bins))
            end
            rate[:, i, xx] = vec(sum(binned, dims=2)) ./ (n_steps / 1000)
        end
        println(xx, " done")
    end

    h5open(out_file, "w") do f
        f["ac"] = ac
        f["rate"] = rate
    end
    println("wrote ", out_file)
end

main()
