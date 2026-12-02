# # #  julia --project=. fig3_4/raster_plotting.jl

using Plots, Measures
gr()  # Set GR as the plotting backend

# # Function to map neuron IDs to colors based on hexadecimal codes (my colors)
function map_neuron_id_to_color_hex(neuron_id)
    if neuron_id <= Ne
#         return "#000000"  # Black in hexadecimal
        return "#004999ff"  
    elseif neuron_id > Ne && neuron_id <= Ne + param["Np"]
        return "#9a003aff"  # Red in hexadecimal
    elseif neuron_id > Ne + param["Np"] && neuron_id <= Ne + param["Np"] + param["Ns"]
        return "#00976dff"  # Green in hexadecimal
    else
        return "#ffb565ff"  # Orange in hexadecimal
    end
end

function plot_raster(bitmatrix::BitMatrix,save_path::String)
    p = plot(legend = false,
        xlims = (1, size(bitmatrix, 2)),  # Set x-axis limits
        ylims = (1, size(bitmatrix, 1) + 1),  # Set y-axis limits to include one more ID for lines
        size = (1000*3, 650*3),  # Set the size of the plot (width, height) in pixels
        rightmargin=20Measures.mm, leftmargin=20Measures.mm, top_margin=20Measures.mm, bottom_margin=20Measures.mm, ticks = false)

    for neuron in 1:size(bitmatrix, 1)
        spikes = findall(bitmatrix[neuron, :])
        for spike in spikes
            plot!(
                [spike, spike],
                [neuron, neuron + 1],
                color = map_neuron_id_to_color_hex(neuron),  # Using hexadecimal color codes
                lw = 5,
                # markersize = 5,
            )
        end
    end

    plot!(framestyle = :box, background_color = :white)

    # xticksfont(visible = false)  # Hide x-axis tick labels
    # yticksfont(visible = false)  # Hide y-axis tick labels
    savefig(p, save_path * ".png")  # Save the plot to the specified file path
    savefig(p, save_path * ".svg")
end

include(joinpath(@__DIR__, "modulation_start_bash_final.jl"))
include(joinpath(@__DIR__, "..", "utils.jl"))

# All simulation data lives under this base directory -- edit this one line to relocate.
BASE_DATA = "/home/ge74coy/mnt/nasgroup/labmembers/fabioveneto/metastability_project_overall/"
loading_directory_param = BASE_DATA * "Fig_supp_training/"
loading_directory = BASE_DATA * "Fig2/"
saving_directory = BASE_DATA * "Fig2/results/"
param = parameters_mod(1,true,loading_directory_param)
Ne = param["Ne"];
Ncells = param["Ncells"];

name = "_disnet_"
# name = "_inhnet_"
re = 0.0
rp = 0.0
rs = 0.0
rv = 0.0
r_str = replace("$re" * "_" * "$rp" * "_" * "$rs" * "_" * "$rv","."=>"");
xx=2

param1 = JLD.load(loading_directory * "parameters/parameters" * "_$(xx)_" * r_str * name * ".jld");

spikes = raw_to_spikes(loading_directory * "frozen_spikes" * "_$(xx)_" * r_str * name * ".jld",param["Ncells"])

spiking_activity = spiketime_to_spikeraster(spikes,param["Ncells"],param1["T"]); # the run's own T, not the script default
# Example spiking data as a bitmatrix (replace this with your own data)
st = 780_000
en = st + 100_000
bitmatrix = spiking_activity[:,st:en]

println("Starting Plotting...")
plot_raster(bitmatrix,saving_directory * "raster_$(name)$(st)_$(xx)_" *  r_str)
println("End plotting")