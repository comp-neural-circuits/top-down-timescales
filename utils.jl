using JSON
function save_param(x_name,x_tuple)
    x_name = replace(x_name,"\n" => "")
    x_name = replace(x_name," " => "")
    x_name = split(x_name,",")
    dict_param = Dict{String,Any}()
    for (j,i) in enumerate(x_tuple)
        for (n,m) in enumerate(x_name)
            if j == n
                dict_param[m] = i
            end
        end
    end
    return dict_param
end

function raw_to_spikes(location_name::String,ncells::Int)
    spikes_a = JLD.load(location_name)
    max_len = 0
    for cc=1:ncells
        if max_len < length(spikes_a["$(cc)"])
            max_len = length(spikes_a["$(cc)"])
        end
    end

    spikess = zeros(ncells,max_len)
    for cc=1:ncells
        if length(spikes_a["$(cc)"]) != 1
            deleteat!(spikes_a["$(cc)"],1)
        end
        spikess[cc,1:length(spikes_a["$(cc)"])] .= spikes_a["$(cc)"]
    end
    return spikess
end

#same as before but spikes are already loaded in a Dict
function raw_to_spikes(spikes_a::Dict{String,Vector{Float64}}, ncells::Int)
    max_len = 0
    for cc=1:ncells
        if max_len < length(spikes_a["$(cc)"])
            max_len = length(spikes_a["$(cc)"])
        end
    end

    spikess = zeros(ncells,max_len)
    for cc=1:ncells
        if length(spikes_a["$(cc)"]) != 1
            deleteat!(spikes_a["$(cc)"],1)
        end
        spikess[cc,1:length(spikes_a["$(cc)"])] .= spikes_a["$(cc)"]
    end
    return spikess
end

function spiketime_to_spikeraster(spikes,sizex,sizey)
    spik = spikes'
    spik_act = falses(sizex,Int(sizey/0.1))
    for j=1:size(spik)[2]
        for i=1:size(spik)[1]
            temp = round(spik[i,j],digits=2)
            if temp != 0
                spik_act[j,Int(round(temp/0.1))] = true
            else
                break
            end
        end
    end
    return spik_act
end

function visualise_raster(spiking_activity, divid = 4)
    spike_shrank = falses(size(spiking_activity)[1],ceil(Int,(size(spiking_activity)[2]/divid)))
    for (z,i) = enumerate(1:divid:size(spiking_activity)[2])
        spike_shrank[:,z] = spiking_activity[:,i]
    end
    spike_shrank
end

function moving_average_assembly(spik,window,npop,nmaxmembers=200)
    slices = zeros(size(spik,2),npop[end])  #for efficiency reasons (not the best way to do it), you do the mean of the window in two steps
    for o in npop
        slices[:,o] = mean(spik[nmaxmembers*(o-1)+1:nmaxmembers*(o),:],dims=1)[:]  #2000 are inh neurons + neurons not in assembly
    end
    en = size(spik,2)-window
    mean_plot_temp = zeros(en,npop[end])
    for i=1:en
           #you can write a recursion to speed it up even more
        mean_plot_temp[i,:] = mean(slices[i:i+window,:],dims=1)[:]

    end
    aa = argmax(mean_plot_temp,dims=2)[:]

    #=
    arg_me_pl = [aa[i][2] for i=1:size(aa,1)]
    min_mean_plot = zeros(size(mean_plot_temp,1))
    for i=1:size(mean_plot_temp,1)
        min_mean_plot[i] = mean(mean_plot_temp[i,Not(arg_me_pl[i])])
    end
    =#

    return maximum(mean_plot_temp,dims=2)[:] , [aa[i][2] for i=1:size(aa,1)]
end

function active_inactive_time_returnall(spika,T_mod,T_offf,nmaxmembers,npop)
    spik = spika[:,T_mod*10:T_offf*10]
    
    window = 200 #20ms
    
    mean_plot_noisy, arg_max_mean_plot = moving_average_assembly(spik,window,npop)
    
    window2 = 100
    mean_plot = movmean(mean_plot_noisy,window2)

    # threshold_up = 0.00048    #mean + 4*std (0.00038 with 3std)
    #threshold_up = 0.00058
    # threshold_up = 0.0008
    threshold_up = 0.001

    up_threshold = findall(mean_plot .> threshold_up)
    # initialize variables
    sequences = []
    current_sequence = 
    try 
        [up_threshold[1]]
    catch #in the case the simulation doesn't have assemblies in it
        0
    end
    if current_sequence == 0
        return size(spik,2)/10000, 0, 0  #whole window inactive, in seconds like the normal return below
    end
    
    # iterate over the sorted array
    for i=2:length(up_threshold)
        # if the current integer is consecutive to the previous integer
        if up_threshold[i] == up_threshold[i-1] + 1
            # add it to the current sequence
            push!(current_sequence, up_threshold[i])
        else
            # add the current sequence to the list of sequences
            push!(sequences, current_sequence)
            # start a new sequence with the current integer
            current_sequence = [up_threshold[i]]
        end
    end
    
    # add the last sequence to the list of sequences
    push!(sequences, current_sequence)

    #If interval is smaller than 1s AND assembly before == assembly after, then merge the two events because it was just noisy (Note that 1s is extremely arbitrary)
    flag = true   
    sequences_compare = copy(sequences)
    while flag
        ind_to_elim = []
        for i=1:length(sequences)-1
            if (sequences[i+1][1] - sequences[i][end] < 1000) && (round(Int,mean(arg_max_mean_plot[sequences[i]])) - round(Int,mean(arg_max_mean_plot[sequences[i+1]])) == 0)
                sequences[i+1] = vcat(sequences[i],sequences[i+1])
                push!(ind_to_elim,i)
            end
        end
        deleteat!(sequences,ind_to_elim)
        if sequences == sequences_compare
            flag = false
        else
            sequences_compare = copy(sequences)
        end
    end

    flag = true
    #to check if the simulation is in the winner takes all scenario
    for first_active_assembly in npop
        count = 0
        for ss=2:length(sequences)
            if first_active_assembly == mean(arg_max_mean_plot[sequences[ss]])
                count += 1
    #         else
    #             println("Different pattern at index $(ss).")
    #             println("Start point of sequences: $(sequences[ss][1])")
    #             println("")
            end
        end
        if count/length(sequences) > 0.5
            flag = false
        end
    end
    
    freq_temp = zeros(length(sequences))
    for (j,i) in enumerate(sequences)
        o = round(Int,mean(arg_max_mean_plot[i[1]:i[end]])) #index of active assembly
        freq_temp[j] = mean(spik[1+nmaxmembers*(o-1):nmaxmembers*(o),Int(i[1]+((window)/2)):Int(i[end]+((window)/2))])
    end
    
    for i in sequences
        i .+= Int(window/2)
    end
    
    time_abovee = zeros(length(sequences))
    for (j,i) in enumerate(sequences)
        time_abovee[j] = i[end] - i[1]
    end
    #time_above_th = mean(time_abovee)
    
    #time_below_th = ((T_offf-T_mod)*10) - time_above_th
    #it excludes the boundaries cases
    time_beloww = zeros(length(sequences)-1)  #n events -> n-1 gaps (was length n, leaving a spurious trailing 0.0)
    for j=1:length(sequences)-1
        time_beloww[j] = sequences[j+1][1] - sequences[j][end]
    end
    #time_below_th = mean(time_beloww)
    return time_beloww ./10000, time_abovee ./10000, freq_temp.*10000  #10_000 due to 0.1ms time scale (to have results in seconds)
end

function calculate_entire_sequence(loading_directory::String,param_tuple::Tuple{String,Int64,Int64},re::Float64,rp::Float64,rss::Vector{Float64},rv::Float64)
    (name, sim_st, sim_en)= param_tuple
    time_above = []
    time_below = []
    ν = []
    for rs in rss
        len_sequences_list_complete1 = []
        len_sequences_list_complete2 = []
        len_sequences_list_complete3 = []
        r_str = replace("$re" * "_" * "$rp" * "_" * "$rs" * "_" * "$rv","."=>"");
        for xx=sim_st:sim_en
            # try
            param1 = JLD.load(loading_directory * "parameters/parameters" * "_$(xx)_" * r_str * name * ".jld");
            Ncells = param1["Ncells"]
            T_modulation = param1["T_modulation"]
            T_off = param1["T_off"]
            Nmaxmembers = param1["Nmaxmembers"]
            Npop = param1["Npop"]
            T = param1["T"]

            spikes = raw_to_spikes(loading_directory * "frozen_spikes" * "_$(xx)_" * r_str * name * ".jld",Ncells)

            spiking_activity = spiketime_to_spikeraster(spikes,Ncells,T);

            below,above,freq = active_inactive_time_returnall(spiking_activity,T_modulation,T_off,Nmaxmembers,1:Npop)

            append!(len_sequences_list_complete1,above)
            append!(len_sequences_list_complete2,below)
            append!(len_sequences_list_complete3,freq)
            # catch
            #     println("File: ",loading_directory * "frozen_spikes" * "_$(xx)" * r_str * name * ".jld" * " damaged!")
            # end
        end
        push!(time_above, len_sequences_list_complete1)
        push!(time_below, len_sequences_list_complete2)
        push!(ν, len_sequences_list_complete3)
    end
    return time_above, time_below, ν
end

function active_inactive_time_per_assembly(spika,T_mod,T_offf,nmaxmembers,npop)
    # Same event detection as active_inactive_time_returnall (keep the two in sync), but split by assembly:
    # each event is credited to its dominant assembly (same label as freq_temp there).
    # active = duration of each event of assembly o; inactive = gap between two consecutive events of the SAME
    # assembly o (other assemblies may be active in between). Gaps before the first / after the last event are excluded.
    spik = spika[:,T_mod*10:T_offf*10]

    window = 200 #20ms
    mean_plot_noisy, arg_max_mean_plot = moving_average_assembly(spik,window,npop)
    window2 = 100
    mean_plot = movmean(mean_plot_noisy,window2)
    threshold_up = 0.001

    time_active = [Float64[] for o in npop]
    time_inactive = [Float64[] for o in npop]

    up_threshold = findall(mean_plot .> threshold_up)
    if isempty(up_threshold) #the simulation doesn't have assemblies in it
        return time_active, time_inactive
    end

    sequences = []
    current_sequence = [up_threshold[1]]
    for i=2:length(up_threshold)
        if up_threshold[i] == up_threshold[i-1] + 1
            push!(current_sequence, up_threshold[i])
        else
            push!(sequences, current_sequence)
            current_sequence = [up_threshold[i]]
        end
    end
    push!(sequences, current_sequence)

    #merge events closer than 1000 bins (100ms) with the same assembly, as in active_inactive_time_returnall
    flag = true
    sequences_compare = copy(sequences)
    while flag
        ind_to_elim = []
        for i=1:length(sequences)-1
            if (sequences[i+1][1] - sequences[i][end] < 1000) && (round(Int,mean(arg_max_mean_plot[sequences[i]])) - round(Int,mean(arg_max_mean_plot[sequences[i+1]])) == 0)
                sequences[i+1] = vcat(sequences[i],sequences[i+1])
                push!(ind_to_elim,i)
            end
        end
        deleteat!(sequences,ind_to_elim)
        if sequences == sequences_compare
            flag = false
        else
            sequences_compare = copy(sequences)
        end
    end

    labels = [round(Int,mean(arg_max_mean_plot[i[1]:i[end]])) for i in sequences] #index of active assembly
    for o in npop
        seq_o = sequences[labels .== o]
        time_active[o] = [(i[end] - i[1])/10000 for i in seq_o]  #10_000 due to 0.1ms time scale (results in seconds)
        time_inactive[o] = [(seq_o[j+1][1] - seq_o[j][end])/10000 for j=1:length(seq_o)-1]
    end
    return time_active, time_inactive
end

function calculate_entire_sequence_per_assembly(loading_directory::String,param_tuple::Tuple{String,Int64,Int64},r_strs::Vector{String}; skip=[])
    # Per-assembly version of calculate_entire_sequence. Not pooled over simulations (assembly o of one
    # simulation is not assembly o of another network): time_active[condition][sim][assembly], in seconds.
    # skip: (xx, r_str, name) simulations to leave out; they get an empty entry so that sim index == xx stays aligned.
    (name, sim_st, sim_en)= param_tuple
    time_active = []
    time_inactive = []
    for r_str in r_strs
        active_cond = []
        inactive_cond = []
        for xx=sim_st:sim_en
            if (xx, r_str, name) in skip
                println("skipping simulation $(xx)_$(r_str)$(name)")
                push!(active_cond, [])
                push!(inactive_cond, [])
                continue
            end
            param1 = JLD.load(loading_directory * "parameters/parameters" * "_$(xx)_" * r_str * name * ".jld");
            Ncells = param1["Ncells"]
            T = param1["T"]

            spikes = raw_to_spikes(loading_directory * "frozen_spikes" * "_$(xx)_" * r_str * name * ".jld",Ncells)
            spiking_activity = spiketime_to_spikeraster(spikes,Ncells,T);

            active,inactive = active_inactive_time_per_assembly(spiking_activity,param1["T_modulation"],param1["T_off"],param1["Nmaxmembers"],1:param1["Npop"])
            push!(active_cond, active)
            push!(inactive_cond, inactive)
        end
        push!(time_active, active_cond)
        push!(time_inactive, inactive_cond)
    end
    return time_active, time_inactive
end


function calculate_entire_sequence(loading_directory::String,param_tuple::Tuple{String,Int64,Int64},re::Float64,rp::Float64,rs::Float64,rvv::Vector{Float64})
    (name, sim_st, sim_en)= param_tuple
    time_above = []
    time_below = []
    ν = []
    for rv in rvv
        len_sequences_list_complete1 = []
        len_sequences_list_complete2 = []
        len_sequences_list_complete3 = []
        r_str = replace("$re" * "_" * "$rp" * "_" * "$rs" * "_" * "$rv","."=>"");
        for xx=sim_st:sim_en
            # try
            param1 = JLD.load(loading_directory * "parameters/parameters" * "_$(xx)_" * r_str * name * ".jld");
            Ncells = param1["Ncells"]
            T_modulation = param1["T_modulation"]
            T_off = param1["T_off"]
            Nmaxmembers = param1["Nmaxmembers"]
            Npop = param1["Npop"]
            T = param1["T"]

            spikes = raw_to_spikes(loading_directory * "frozen_spikes" * "_$(xx)_" * r_str * name * ".jld",Ncells)

            spiking_activity = spiketime_to_spikeraster(spikes,Ncells,T);

            below,above,freq = active_inactive_time_returnall(spiking_activity,T_modulation,T_off,Nmaxmembers,1:Npop)

            append!(len_sequences_list_complete1,above)
            append!(len_sequences_list_complete2,below)
            append!(len_sequences_list_complete3,freq)
            # catch
            #     println("File: ",loading_directory * "frozen_spikes" * "_$(xx)" * r_str * name * ".jld" * " damaged!")
            # end
        end
        push!(time_above, len_sequences_list_complete1)
        push!(time_below, len_sequences_list_complete2)
        push!(ν, len_sequences_list_complete3)
    end
    return time_above, time_below, ν
end

function calculate_entire_sequence_mixed(percentage_dis_inh::Float64,plastic_group::Int64,loading_directory::String,param_tuple::Tuple{Int64,Int64},re::Float64,rp::Float64,rss::Vector{Float64},rv::Float64)
    (sim_st, sim_en)= param_tuple
    time_above = []
    time_below = []
    ν = []
    name = "_mixed_"
    for rs in rss
        len_sequences_list_complete1 = []
        len_sequences_list_complete2 = []
        len_sequences_list_complete3 = []
        r_str = replace("$re" * "_" * "$rp" * "_" * "$rs" * "_" * "$rv","."=>"");
        for xx=sim_st:sim_en
            # try
            param1 = JLD.load(loading_directory * "parameters/parameters" * "_early_mixed_$(Int(percentage_dis_inh*100))" * "_$(xx)_" * r_str * name * "$(plastic_group)" * ".jld");
            Ncells = param1["Ncells"]
            T_modulation = param1["T_modulation"]
            T_off = param1["T_off"]
            Nmaxmembers = param1["Nmaxmembers"]
            Npop = param1["Npop"]
            T = param1["T"]

            spikes = raw_to_spikes(loading_directory * "frozen_spikes" * "_early_mixed_$(Int(percentage_dis_inh*100))" * "_$(xx)_" * r_str * name * "$(plastic_group)" * ".jld",param["Ncells"])

            spiking_activity = spiketime_to_spikeraster(spikes,Ncells,T);

            below,above,freq = active_inactive_time_returnall(spiking_activity,T_modulation,T_off,Nmaxmembers,1:Npop)

            append!(len_sequences_list_complete1,above)
            append!(len_sequences_list_complete2,below)
            append!(len_sequences_list_complete3,freq)
            # catch
            #     println("File: ",loading_directory * "frozen_spikes" * "_$(xx)" * r_str * name * ".jld" * " damaged!")
            # end
        end
        push!(time_above, len_sequences_list_complete1)
        push!(time_below, len_sequences_list_complete2)
        push!(ν, len_sequences_list_complete3)
    end
    return time_above, time_below, ν
end

function calculate_entire_sequence_mixed(percentage_dis_inh::Float64,plastic_group::Int64,loading_directory::String,param_tuple::Tuple{Int64,Int64},re::Float64,rp::Float64,rs::Float64,rvv::Vector{Float64})
    (sim_st, sim_en)= param_tuple
    time_above = []
    time_below = []
    ν = []
    name = "_mixed_"
    for rv in rvv
        len_sequences_list_complete1 = []
        len_sequences_list_complete2 = []
        len_sequences_list_complete3 = []
        r_str = replace("$re" * "_" * "$rp" * "_" * "$rs" * "_" * "$rv","."=>"");
        for xx=sim_st:sim_en
            # try
            param1 = JLD.load(loading_directory * "parameters/parameters" * "_early_mixed_$(Int(percentage_dis_inh*100))" * "_$(xx)_" * r_str * name * "$(plastic_group)" * ".jld");
            Ncells = param1["Ncells"]
            T_modulation = param1["T_modulation"]
            T_off = param1["T_off"]
            Nmaxmembers = param1["Nmaxmembers"]
            Npop = param1["Npop"]
            T = param1["T"]
            spikes = raw_to_spikes(loading_directory * "frozen_spikes" * "_early_mixed_$(Int(percentage_dis_inh*100))" * "_$(xx)_" * r_str * name * "$(plastic_group)" * ".jld",param["Ncells"])

            spiking_activity = spiketime_to_spikeraster(spikes,Ncells,T);

            below,above,freq = active_inactive_time_returnall(spiking_activity,T_modulation,T_off,Nmaxmembers,1:Npop)

            append!(len_sequences_list_complete1,above)
            append!(len_sequences_list_complete2,below)
            append!(len_sequences_list_complete3,freq)
            # catch
            #     println("File: ",loading_directory * "frozen_spikes" * "_$(xx)" * r_str * name * ".jld" * " damaged!")
            # end
        end
        push!(time_above, len_sequences_list_complete1)
        push!(time_below, len_sequences_list_complete2)
        push!(ν, len_sequences_list_complete3)
    end
    return time_above, time_below, ν
end

function ramping_up_value(t,T_stim,n_seconds_tomaximum,r_ext=5)
    #println("Percentage of stimulus at 1s = ", round(Int,100/n_seconds_tomaximum), " %")
    y = (t -T_stim*10) / (n_seconds_tomaximum/5 * 10_000) + r_ext
    if y >= 10 #10 is maxium upper-bound (it's equivalent to probability = 1 to have a Poisson spike at that timestep)
        y = 10
    end
    return y
end

#Fig 2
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

using StatsBase
function bin_spikes(spikes_by_unit::Matrix{Float64}; bin_size_ms::Int64=5, t_start=10_000, t_stop=150_000)
    # Ensure there is data to process
    if isempty(spikes_by_unit) || all(isempty, spikes_by_unit)
        return Matrix{Int}(undef, 0, 0), Float64[]
    end

    # Create the bin edges. We add a small epsilon to t_stop to ensure the last spike is included.
    bin_edges = range(t_start, stop=t_stop + bin_size_ms, step=bin_size_ms) #*10 to convert ms to 0.1ms units

    # Get the number of units
    n_units, _ = size(spikes_by_unit)
    
    # Pre-allocate the counts matrix for efficiency
    bin_size = length(collect(bin_edges))
    counts = zeros(Int, n_units, bin_size-1)
    # Manually calculate the histogram of spike counts for each unit
    for i=1:n_units
        h = fit(Histogram, spikes_by_unit[i,:], collect(bin_edges))
        # h.edges
        counts[i,:] = h.weights
    end
    return counts
end

#Fig4
function activation_sequences(spika,T_mod,T_offf,npop)
    spik = spika[:,T_mod*10:T_offf*10]
    
    window = 200
    
    mean_plot_noisy, arg_max_mean_plot = moving_average_assembly(spik,window,npop)
    
    window2 = 100
    mean_plot = movmean(mean_plot_noisy,window2)

    # threshold_up = 0.00048    #mean + 4*std (0.00038 with 3std)
    #threshold_up = 0.00058
    # threshold_up = 0.0008
    threshold_up = 0.001

    up_threshold = findall(mean_plot .> threshold_up)
    # initialize variables
    sequences = []
    current_sequence = 
    try 
        [up_threshold[1]]
    catch #in the case the simulation doesn't have assemblies in it
        return [], []
    end
    
    # iterate over the sorted array
    for i=2:length(up_threshold)
        # if the current integer is consecutive to the previous integer
        if up_threshold[i] == up_threshold[i-1] + 1
            # add it to the current sequence
            push!(current_sequence, up_threshold[i])
        else
            # add the current sequence to the list of sequences
            push!(sequences, current_sequence)
            # start a new sequence with the current integer
            current_sequence = [up_threshold[i]]
        end
    end
    
    # add the last sequence to the list of sequences
    push!(sequences, current_sequence)

    #If interval is smaller than 1s AND assembly before == assembly after, then merge the two events because it was just noisy (Note that 1s is extremely arbitrary)
    flag = true   
    sequences_compare = copy(sequences)
    while flag
        ind_to_elim = []
        for i=1:length(sequences)-1
            if (sequences[i+1][1] - sequences[i][end] < 1000) && (round(Int,mean(arg_max_mean_plot[sequences[i]])) - round(Int,mean(arg_max_mean_plot[sequences[i+1]])) == 0)
                sequences[i+1] = vcat(sequences[i],sequences[i+1])
                push!(ind_to_elim,i)
            end
        end
        deleteat!(sequences,ind_to_elim)
        if sequences == sequences_compare
            flag = false
        else
            sequences_compare = copy(sequences)
        end
    end

    labelling_assembly = Dict{Int,Vector{Int}}() #associate activation time with number of assembly
    for i in npop #initilaiztion
        labelling_assembly[i] = [0]
    end

    for i in sequences 
        append!(labelling_assembly[round(Int,mean(arg_max_mean_plot[i]))],(length(i)))
    end
    for i in npop #remove initialization
        if length(labelling_assembly[i]) > 1
            deleteat!(labelling_assembly[i],1)
        end
    end

    #= to plot it
    p = plot()
    for k ∈ keys(labelling_assembly)
        boxplot!(labelling_assembly[k], label = string(k))
    end
    display(p)
    =#

    for i in sequences
        i .+= Int(window/2)
    end
    return sequences, labelling_assembly
end