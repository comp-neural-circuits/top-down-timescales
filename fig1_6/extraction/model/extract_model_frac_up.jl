# Model-side analog of the real opto up/down analysis: pull per-E-neuron windowed
# firing rates from EXISTING fig5 mixed-network simulations (percentage_dis_inh in
# {0.25, 0.5, 0.75}, plastic_group=0 -- the whole-SST-population-driven condition,
# matching the real optotagging protocol where all SST cells are activated at once)
# so a "frac_up" analogous to the mouse-level metric can be computed per simulated
# "session" (one xx repeat) and related to percentage_dis_inh.
#
# Read-only against /home/ge74coy/mnt/nasgroup/.../Fig5/{frozen_spikes,parameters}/*
# (already-run simulations, not recomputed). Writes one CSV per (pdi, xx, rs) into a
# NEW results folder (never overwrites existing Fig5 output folders): rows = E-neuron
# index (1:Ne), columns = window index -- windowed firing rate (Hz) over
# [T_modulation, T_off], bin width WINDOW_MS. rs=0.0 is the baseline/"before" run;
# rs=0.18 and rs=0.35 are two SST-activation ("during") strengths, both extracted so
# the Python side can check robustness to activation strength.
#
# Run:
#   julia --project=../../.. extract_model_frac_up.jl <pdi_percent:25|50|75> <xx:1-10>

using JLD, CSV, DataFrames

include(joinpath(@__DIR__, "..", "..", "..", "utils.jl"))

# Simulation data root and Allen-cache results root -- edit these two lines to relocate.
const BASE_DATA = "/home/ge74coy/mnt/nasgroup/labmembers/fabioveneto/metastability_project_overall/"
const BASE_CACHE = "/home/ge74coy/mnt/nasgroup/labmembers/fabioveneto/allen_np_cache/"
const DATA_DIR = BASE_DATA * "Fig5/"
const SAVE_DIR = BASE_CACHE * "optodrive_results/model/Fig5_results_model_frac_up_control/"
mkpath(SAVE_DIR)

const WINDOW_MS = 5000
const PLASTIC_GROUP = 0
const RS_STRS = ["00", "018", "035"]

function process_one(pdi::Int, xx::Int, rs_str::String)
    tag = "$(pdi)_$(xx)_00_00_$(rs_str)_00_mixed_$(PLASTIC_GROUP)"
    spike_file = DATA_DIR * "frozen_spikes_early_mixed_" * tag * ".jld"
    param_file = DATA_DIR * "parameters/parameters_early_mixed_" * tag * ".jld"
    out_file = SAVE_DIR * "rate_windows_pdi$(pdi)_xx$(xx)_rs$(rs_str).csv"

    if isfile(out_file)
        println("skip (exists): ", out_file)
        return
    end
    if !isfile(spike_file) || !isfile(param_file)
        println("ERROR missing source file for tag=", tag)
        return
    end

    p = JLD.load(param_file)
    Ne = p["Ne"]
    Ncells = p["Ncells"]
    Tmod = p["T_modulation"]
    Toff = p["T_off"]

    spikes = raw_to_spikes(spike_file, Ncells)
    e_spikes = spikes[1:Ne, :]

    counts = bin_spikes(e_spikes; bin_size_ms=WINDOW_MS, t_start=Tmod, t_stop=Toff)
    rate_hz = counts ./ (WINDOW_MS / 1000)

    df = DataFrame(rate_hz, :auto)
    CSV.write(out_file, df)
    println(tag, " -> ", size(rate_hz), " (E-neurons x windows) -> ", out_file)
end

function main()
    pdi = parse(Int, ARGS[1])
    xx = parse(Int, ARGS[2])
    for rs_str in RS_STRS
        process_one(pdi, xx, rs_str)
    end
end

main()
