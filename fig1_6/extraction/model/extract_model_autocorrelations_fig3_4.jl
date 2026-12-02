# Reconstructed, parameterized version of the "Panel .. (timescales)" cell in
# fig3_4/modulation_analysis_jl.ipynb -- the script that actually produced
# autocorrelations_{inhnet,disnet}_{rs,rv}.h5 (already present on the NAS; this
# file documents/reproduces how, it does not need to be re-run for the analysis
# notebooks in this folder to work). See extract_model_autocorrelations_fig5.jl for
# the InhNet-to-DisNet mixed-network version; this is the two pure-endpoint version.
#
# Run:
#   julia --project=../../.. extract_model_autocorrelations_fig3_4.jl rs inhnet
#   julia --project=../../.. extract_model_autocorrelations_fig3_4.jl rv disnet

using JLD, HDF5, Statistics, StatsBase

# modulation_start_bash_final.jl runs a `for parameter in ARGS; sim(...); end` loop at
# its own bottom (harmless when included from a notebook, where ARGS is empty -- not
# harmless here, where ARGS carries THIS script's own CLI args and would be mis-parsed
# as simulation parameters). Shield ARGS during the include, restore right after.
_my_args = copy(ARGS)
empty!(ARGS)
include(joinpath(@__DIR__, "..", "..", "..", "fig3_4", "modulation_start_bash_final.jl"))
append!(ARGS, _my_args)
include(joinpath(@__DIR__, "..", "..", "..", "utils.jl"))

# All simulation data lives under this base directory -- edit this one line to relocate.
# Not `const`: the included simulation script already declares BASE_DATA as a plain global.
BASE_DATA = "/home/ge74coy/mnt/nasgroup/labmembers/fabioveneto/metastability_project_overall/"
const LOADING_DIR_PARAM = BASE_DATA * "Fig_supp_training/"
const LOADING_DIR = BASE_DATA * "Fig2/"
const SAVING_DIR = BASE_DATA * "Fig2/results/"
mkpath(SAVING_DIR)

const XXX = 10
const BIN_SIZE_MS = 30
const MAX_TIME_LAG_MS = 1000

function main()
    target_folder = ARGS[1]   # "rs" or "rv"
    suf = ARGS[2]              # "inhnet" or "disnet"
    sst_hebb = suf == "disnet"
    name = "_" * suf * "_"

    out_file = SAVING_DIR * "autocorrelations" * name * target_folder * ".h5"
    if isfile(out_file)
        println("skip (exists, not overwriting): ", out_file)
        return
    end

    param = parameters_mod(1, sst_hebb, LOADING_DIR_PARAM)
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
            spike_file = LOADING_DIR * "frozen_spikes_$(xx)_" * r_str * name * ".jld"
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
