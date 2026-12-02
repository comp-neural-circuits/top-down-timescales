# Same extraction as extract_model_frac_up.jl, but for the two PURE endpoints of the
# percentage_dis_inh axis -- fig3_4's InhNet (SST_hebb=false, no SST plasticity at all;
# the pdi=0 endpoint) and DisNet (SST_hebb=true, all SST-E synapses Hebbian-plastic;
# the pdi=1 endpoint) -- so the fig5 mixed-network sweep (pdi in {0.25,0.5,0.75}) can be
# shown alongside its two limiting cases on the same frac_up-vs-pdi plot.
#
# Read-only against /home/ge74coy/mnt/nasgroup/.../Fig2/{frozen_spikes,parameters}/*
# (already-run simulations). Writes to a NEW results folder under Fig2/, same
# rate_windows CSV format (rows = E-neuron index, columns = window index, Hz) as the
# fig5 mixed-network extraction.
#
# Run:
#   julia --project=../../.. extract_model_frac_up_fig3_4.jl <suf:inhnet|disnet> <xx:1-10>

using JLD, CSV, DataFrames

include(joinpath(@__DIR__, "..", "..", "..", "utils.jl"))

# Simulation data root and Allen-cache results root -- edit these two lines to relocate.
const BASE_DATA = "/home/ge74coy/mnt/nasgroup/labmembers/fabioveneto/metastability_project_overall/"
const BASE_CACHE = "/home/ge74coy/mnt/nasgroup/labmembers/fabioveneto/allen_np_cache/"
const DATA_DIR = BASE_DATA * "Fig2/"
const SAVE_DIR = BASE_CACHE * "optodrive_results/model/Fig2_results_model_frac_up_control/"
mkpath(SAVE_DIR)

const WINDOW_MS = 5000
const RS_STRS = ["00", "018", "035"]

function process_one(suf::String, xx::Int, rs_str::String)
    tag = "$(xx)_00_00_$(rs_str)_00_" * suf * "_"
    spike_file = DATA_DIR * "frozen_spikes_" * tag * ".jld"
    param_file = DATA_DIR * "parameters/parameters_" * tag * ".jld"
    out_file = SAVE_DIR * "rate_windows_$(suf)_xx$(xx)_rs$(rs_str).csv"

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
    suf = ARGS[1]
    xx = parse(Int, ARGS[2])
    for rs_str in RS_STRS
        process_one(suf, xx, rs_str)
    end
end

main()
