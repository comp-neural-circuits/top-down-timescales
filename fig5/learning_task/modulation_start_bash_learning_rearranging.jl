using Distributions, Random, Statistics, SparseArrays, Plots, JLD, InvertedIndices,  NaNStatistics, LaTeXStrings, Base.Threads, CSV, DataFrames,StatsBase
include(joinpath(@__DIR__, "..", "..", "utils.jl"));
#  julia --project=. fig5/learning_task/modulation_start_bash_learning_rearranging.jl "<comma-separated parameter line>"
################################################################################

parameter_values = ARGS
function sim(zz,re,rp,rs,rv,xx,percentage_dis_inh,plastic_group,target_mod,location_weights_name, saving_directory) #runs simulation given weight matrix and subpopulations
    weight_time = 570_000

    param = parameters_mod_mixed(percentage_dis_inh, zz, location_weights_name)
    #For really common variables, I'll transform Dict to variables
    Ne = param["Ne"]
    Np = param["Np"]
    Ns = param["Ns"]
    Ne_not_in_assemblies = param["Ne_not_in_assemblies"]
    Ncells = param["Ncells"]
    T = param["T"]
    dt=param["dt"]
    N_trials = param["N_trials"]
    train_start = param["train_start"]
    stim_time = param["stim_time"]
    gap_time = param["gap_time"]
    t_weightsave = param["t_weightsave"]
    stim_rate = param["stim_rate"]
    # Npop_new = param["Npop_new"]

    T_plasticity = param["T_plasticity"]
    T_off = param["T_off"]
    jeemin = param["jeemin"]
    jeemax = param["jeemax"]
    jepmin = param["jepmin"]
    jepmax = param["jepmax"]
    jesmin = param["jesmin"]
    jesmax = param["jesmax"]
    tau_ipv = param["tau_ipv"]
    tau_isst = param["tau_isst"]
    tau_minus = param["tau_minus"]
    tau_y = param["tau_y"]
    tau_plus = param["tau_plus"]
    tau_x = param["tau_x"]
    eta_pv = param["eta_pv"]
    a_pre = param["a_pre"]
    a_post = param["a_post"]
    taue = param["taue"]
    taup = param["taup"]
    taus = param["taus"]
    tauv = param["tauv"]
    vth_e = param["vth_e"]
    vth_i = param["vth_i"]
    vre = param["vre"]
    r_ext = param["r_ext"]
    je0 = param["je0"]
    jp0 = param["jp0"]
    js0 = param["js0"]
    jv0 = param["jv0"]
    tauedecay = param["tauedecay"]
    taupdecay = param["taupdecay"]
    tausdecay = param["tausdecay"]
    tauvdecay = param["tauvdecay"]
    taurefrac = param["taurefrac"] 
    A2_minus = param["A2_minus"]
    A3_minus = param["A3_minus"]
    A2_plus = param["A2_plus"]
    A3_plus = param["A3_plus"]
    Nspikes = param["Nspikes"]
    PV_symmetric = param["PV_symmetric"]
    r0_pv = param["r0_pv"]
    p_EE = param["p_EE"]


    #Save the new variables introduced
    # param["stimuli_type"] = stimuli_type #assembly stimulated
    param["weight_time"] = weight_time
    param["re"] = re
    param["rp"] = rp
    param["rs"] = rs
    param["rv"] = rv
    param["xx"] = xx

    fid = JLD.load(location_weights_name * "weights_mixed_single_mixed_$(Int(percentage_dis_inh*100))" * param["name"] * "$(zz)" * ".jld")
    weights = Matrix(fid["$(weight_time)"])

    produced_param = JLD.load(location_weights_name * "parameters/" * "produced_parameters_mixed_$(Int(percentage_dis_inh*100))" * param["name"] * "$(zz)" * ".jld")
    Ie = convert(Vector{Float64}, produced_param["Ie_$(weight_time)"])
    Is = convert(Vector{Float64}, produced_param["Is_$(weight_time)"])
    Ip = convert(Vector{Float64}, produced_param["Ip_$(weight_time)"])
    Iv = convert(Vector{Float64}, produced_param["Iv_$(weight_time)"])
    I_ext = convert(Vector{Float64}, produced_param["I_ext_$(weight_time)"])
    v  = convert(Vector{Float64}, produced_param["v_$(weight_time)"])
    x  = convert(Vector{Float64}, produced_param["x_$(weight_time)"])
    y  = convert(Vector{Float64}, produced_param["y_$(weight_time)"])
    r1 = convert(Vector{Float64}, produced_param["r1_$(weight_time)"])
    r2 = convert(Vector{Float64}, produced_param["r2_$(weight_time)"])
    o1 = convert(Vector{Float64}, produced_param["o1_$(weight_time)"])
    o2 = convert(Vector{Float64}, produced_param["o2_$(weight_time)"])
    # Ie = produced_param["Ie_$(weight_time)"]
    # Is = produced_param["Is_$(weight_time)"]
    # Ip = produced_param["Ip_$(weight_time)"]
    # Iv = produced_param["Iv_$(weight_time)"]
    # I_ext = produced_param["I_ext_$(weight_time)"]
    # v = produced_param["v_$(weight_time)"]
    # x = produced_param["x_$(weight_time)"]
    # y = produced_param["y_$(weight_time)"]
    # r1 = produced_param["r1_$(weight_time)"]
    # r2 = produced_param["r2_$(weight_time)"]
    # o1 = produced_param["o1_$(weight_time)"]
    # o2 = produced_param["o2_$(weight_time)"]

    temp_weights = Matrix(fid["$(1)"])
    sumwee0 = zeros(Ne) #array for initial summed E weight for every E neuron; for homeostatic normalisation
    Nee = zeros(Int,Ne) #later number of incoming E->E inputs for every E neuron; for homeostatic normalisation
    for cc=1:Ne
        for dd = 1:Ne
            sumwee0[cc] += temp_weights[dd,cc] #initial summed excitatory input to an E neuron
            if temp_weights[dd,cc] > 0
                Nee[cc] += 1 #number of E to E connections for subtractive normalisation later
            end
        end
    end

    println("Used inputs: " * location_weights_name * "parameters/" * "weights_mixed_single_mixed_$(Int(percentage_dis_inh*100))" * param["name"] * "$(zz)" * ".jld")
    
    ###initialisation###
    times = []
    for cc=1:Ncells
        push!(times,zeros(Nspikes))
    end
    ns = zeros(Int,Ncells) #spike recording for each neuron (accumulated number of spikes for each neuron)

    I_top= zeros(Ncells) 
    
    if param["rv"] != 0
        range_rerv = Ne+Np+Ns+1:Ncells
        rchange = param["rv"] * jv0 * r_ext
    elseif param["re"] !=0 
        range_rerv = 1:Ne
        rchange = param["re"] * je0 * r_ext
    elseif param["rs"] !=0 
        if plastic_group == 0 #false means you stimulate the entire SST population
            range_rerv = Ne+Np+1:Ne+Np+Ns
        elseif plastic_group == 1 #you stimulate ONLY the plastic connections
            range_rerv = param["range_plast_sst"]
        elseif plastic_group == 2 #you stimulate ONLY the static connections
            difference_set = setdiff(Set(Ne+Np+1:Ne+Np+Ns), Set(param["range_plast_sst"]))
            range_rerv = sort(collect(difference_set))
        end
        rchange = param["rs"] * js0 * r_ext
    elseif param["rp"] !=0 
        range_rerv = Ne+1:Ne+Np
        rchange = param["rp"] * jp0 * r_ext
    else
        range_rerv = 0
        rchange = 0
    end

    if param["rs"] != 0 && param["rv"] != 0
        rchange = param["rs"] * js0 * r_ext
        range_rerv = Ne+Np+1:Ncells
    end

    param["mu_neuron"] = 0  #parameters that change the distribution across neurons
    param["sigma_neuron"] = rchange
    param["theta_time"] = 0 #fixed parameters that decide the level of fluctuatation over time
    param["sigma_time"] = 0

    gaussian_mu = rand(Normal(param["mu_neuron"],param["sigma_neuron"]),range_rerv[end] - range_rerv[1]+1)

    # num_ass = round(Int,stimuli_type) #NORMAL WAY TO DO IT
    # param["num_ass"] = num_ass
    # indices_sample_procedure = shuffle!(collect(param["Nmaxmembers"]*(param["num_ass"]-1)+1:param["Nmaxmembers"]*(param["num_ass"])))

    rx=ones(Ncells) .* r_ext #input rates

    if param["save_weights"]
        weight_matrix_save = Dict()
        weight_matrix_save["0"] = copy(sparse(weights[1:Ne,1:Ne]))
    end

    lastSpike = zeros(Ncells) #will record last spike time for each neuron

    Nsteps = round(Int,T/dt) #timesteps for simulation
    inormalize = round(Int,param["dtnormalize"]/dt) #homeostatic normalisation every inormalised step
    # inormalize *= 20 #dtnormalize is 20ms, so we are at X times that right now
    # inormalize *= 10 #dtnormalize is 20ms, so we are at X times that right now

    r_str = replace("$re" * "_" * "$rp" * "_" * "$rs" * "_" * "$rv","."=>"")

    count_add = zeros(Ncells)

    # if stimuli_type <= param["Npop"]
    # description_save = "_learning_$(xx)_" * r_str * param["name"]
    description_save = "_learning_rearranging_mixed_$(Int(percentage_dis_inh*100))_$(xx)_" * r_str * param["name"] * "$(plastic_group)"
    # else
        # description_save = "_from_active_outside_$(xx)_" * r_str * param["name"] * "stimuli_$(stimuli_type)"
    # end

    param["description_save"] = description_save
    saving_directory *= target_mod * "/"
    mkpath(saving_directory * "parameters/")

    name_dictio = saving_directory * "frozen_spikes" * param["description_save"] * ".jld"
    if param["save_spikes"]
        spikes_dict = Dict()
        for cc=1:Ncells #initialization of keys
            spikes_dict["$(cc)"] = 0
        end
        # JLD.save(name_dictio,spikes_dict)
        robust_save(JLD.save, name_dictio, spikes_dict)
    end 

    ### CLUSTER AND STIMULATION DEFINITIONS ###
    ### CLUSTER DEFINITIONS ###
    
    Nmaxmembers = param["Nmaxmembers"] 
    Npop_old = param["Npop"] 
    
    # Define the base pool of eligible neurons
    eligible_neurons = collect(1 : (Ne - Ne_not_in_assemblies))
    
    # 1. Create ONE local RNG for the entire sorting process
    rng = MersenneTwister(1234 * xx) # Your chosen seed
    
    # 2. Shuffle the entire pool EXACTLY ONCE
    shuffle!(rng, eligible_neurons)

    param["eligible_neurons"] = eligible_neurons #save the order of eligible neurons, so that you can use it for the next simulations with the same parameters (but different seeds) to have the same clusters but different stimulation order
    
    popmembers = zeros(Int64, Npop_old, Nmaxmembers)

    for xx = 1:Npop_old
        # 3. Slice the single shuffled array into distinct, non-overlapping chunks
        start_idx = (xx - 1) * Nmaxmembers + 1
        end_idx = xx * Nmaxmembers
        
        popmembers[xx, :] = eligible_neurons[start_idx : end_idx]
    end

    # Stimulation ORDER
    Assembly_index = [1:Npop_old;]::Vector{Int64}
    stimulation = shuffle(Assembly_index) # Stimulation Slots #first trial
    
    for ii = 2:N_trials
        shuffle!(Assembly_index) # random stimulation order
        while stimulation[end] == Assembly_index[1] 
            shuffle!(Assembly_index)
        end
        append!(stimulation, Assembly_index)
    end

    stim = zeros(Npop_old * N_trials, 4) # Rows, number of stimulations
    for i = 1:size(stimulation)[1]
        stim[i,1] = stimulation[i]    # stimulation order
        stim[i,2] = train_start + (i-1) * (stim_time + gap_time)              
        stim[i,3] = (train_start + stim_time) + (i-1) * (stim_time + gap_time)
        stim[i,4] = stim_rate # stimulation order rate increase
        # 1s stimulation, 1s gap
    end

    rand_vals = zeros(Ncells)
    INP = falses(Ncells)::BitVector

    ns_prev = zeros(Int64,Ncells)
    tt_prev = 0
    
    print_interval = round(Int, Nsteps/20)


    ######BEGIN MAIN SIMULATION LOOP######
    println("starting simulation")
    for tt = 1:Nsteps #loop over time
        ###BIOLOGICAL TIME
        t = dt*tt
        tprev = (dt*(tt-1)) #time one timestep before
        ###END BIOLOGICAL TIME

        if mod(tt, print_interval) == 1
        # if mod(tt, round(Int, Nsteps/20)) == 1  #print percent complete
            print("\r$description_save: $(round(Int, 100*tt/Nsteps))% complete\n")
            
            # 1. Overall mean E-E weight
            mean_EE = mean(weights[1:Ne,1:Ne]) * (1/p_EE)
            println("Mean excitatory synaptic weight: ", mean_EE, " nS") 
            
            # 2. Track OLD assemblies (Decaying)
            temp_weights_old = 0.0
            for o = 1:Npop_old
                # Old assemblies were contiguous blocks
                idx_old = 1+(o-1)*Nmaxmembers : o*Nmaxmembers
                # Using @views prevents Julia from allocating new memory for the matrix slice
                temp_weights_old += @views sum(weights[idx_old, idx_old])
            end
            mean_old = (temp_weights_old / (Npop_old * Nmaxmembers^2)) * (1/p_EE)
            println("Mean weight of OLD assemblies (decaying): ", mean_old, " nS")
            
            # 3. Track NEW assemblies (Growing)
            temp_weights_new = 0.0
            for n = 1:Npop_old
                # New assemblies are defined in the popmembers array
                idx_new = popmembers[n, :]
                temp_weights_new += @views sum(weights[idx_new, idx_new])
            end
            mean_new = (temp_weights_new / (Npop_old * Nmaxmembers^2)) * (1/p_EE)
            println("Mean weight of NEW assemblies (growing):  ", mean_new, " nS")
            
            println("--------------------------------------------------")
            # temp_weights = 0
            # for o=Npop_old+1:Npop_old+Npop_new
            #     temp_weights += sum(weights[1+(o-1)*Nmaxmembers:o*Nmaxmembers,1+(o-1)*Nmaxmembers:o*Nmaxmembers])*(1/p_EE)
            # end
            # println("mean excitatory synaptic weight of one NEW assembly: ",temp_weights/(Npop_new*Nmaxmembers^2)," nS") #so far includes zero synapses, so multiply by 1/p ((approx)
            
            #Note: if you see the firing rate  = 0.0Hz in the print on terminal, it's because save_partial=true and ns[] is not updated 
            println("mean excitatory firing rate: ",mean((ns[1:Ne] .- ns_prev[1:Ne])/((tt - tt_prev)/10000))," Hz")
            println("mean pv firing rate: ",mean((ns[Ne+1:Ne+Np] .- ns_prev[Ne+1:Ne+Np])/((tt - tt_prev)/10000))," Hz")
            println("mean sst firing rate: ",mean((ns[Ne+Np+1:Ne+Np+Ns] .- ns_prev[Ne+Np+1:Ne+Np+Ns])/((tt - tt_prev)/10000))," Hz")
            println("mean vip firing rate: ",mean((ns[Ne+Np+Ns+1:Ncells] .- ns_prev[Ne+Np+Ns+1:Ncells])/((tt - tt_prev)/10000))," Hz")
            ns_prev = copy(ns)
            tt_prev = copy(tt)
        end

        for ss = 1:size(stim)[1] #looping over subpopulations of E neurons
            if (tprev<stim[ss,2]) && (t>=stim[ss,2])  #just entered stimulation period   theoretically equivalent to t ==  stim[ss,2]
                ipop = round(Int,stim[ss,1]) #number of subpopulation
                for ii = 1:Nmaxmembers #loop over all members of a subpopulation
                    if popmembers[ipop,ii] == 0 #because popmembers was initialised with zero matrix (? no it wasn't)
                        break
                    end
                    rx[popmembers[ipop,ii]] += stim[ss,4] #increase input rate to E neuron in subpopulation  (YOU EXCITE WHEN IT ENTERS ITS STIMULATION PERIOD)
                end
                if range_rerv != 0
                    I_top[range_rerv] += gaussian_mu #to avoid transients at the beginning
                end
            end
            if (tprev<stim[ss,3]) && (t>=stim[ss,3]) #just left stimulation period
                ipop = round(Int,stim[ss,1])
                for ii = 1:Nmaxmembers
                    if popmembers[ipop,ii] == 0
                        break
                    end
                    rx[popmembers[ipop,ii]] -= stim[ss,4]    #AND THEN REMOVE THE EXCITATION
                end
                if range_rerv != 0
                    I_top[range_rerv] -= gaussian_mu #to avoid transients at the beginning
                end
            end
        end #end loop over stimuli 

        ###NORMALIZATION###
        if (mod(tt,inormalize) == 0) && ((t < T_plasticity || t > T_off)) #excitatory synaptic normalisation
            for cc = 1:Ne
                sumwee = sum(weights[1:Ne,cc])
                cond = weights[1:Ne,cc] .> 0.
                weights[1:Ne,cc] .-= ((sumwee-sumwee0[cc])/Nee[cc]) .* cond
                weights[findall((weights[1:Ne,cc] .< jeemin) .*cond),cc] .= jeemin
                weights[findall((weights[1:Ne,cc] .> jeemax) .*cond),cc] .= jeemax
            end
        end
        ###END PROGRESS###


        ###POISSON INPUT###
        rand!(rand_vals)
        INP .= rand_vals .<= (rx .* dt)
        # INP = (rand(Uniform(),Ncells) .<= rx.*dt)::BitVector  #creating a train of inputs. if rx.*dt is clse to 1 (it means the stimulation frequency is high), high change that the 
        #the external input rx will create an input current INP
        ###POISSON INPUT END##

        # if t == param["T_stim"]
        #     println("Stimulation Start...")
        # end

        # if (t >= param["T_stim"])
        #     rx[indices_sample_procedure[1:param["pattern_completion_number"]]] .= ramping_up_value(tt,param["T_stim"],param["n_seconds_tomaximum"],r_ext)
        # end

        ###START UPDATING EVERY NEURON DURING THIS TIMESTEP####

        spiked = falses(Ncells) #spike occurence

        for cc = 1:Ncells
            ###plasticity detectors, forward euler###
            if (t < T_plasticity || t > T_off)
                x[cc] += -dt*x[cc]/tau_ipv #inhibitory traces
                y[cc] += -dt*y[cc]/tau_isst #inhibitory traces
                o1[cc] += -dt*o1[cc]/tau_minus #triplet terms
                o2[cc] += -dt*o2[cc]/tau_y
                r1[cc] += -dt*r1[cc]/tau_plus
                r2[cc] += -dt*r2[cc]/tau_x
            end
    
            ###UPDATE CUrrent BECAUSE OF POISSON INPUT###
            #for input spike trains

            if INP[cc]
                if cc <= Ne
                    I_ext[cc] += je0/tauedecay
                elseif Ne < cc <= (Ne+Np)
                    I_ext[cc]+= jp0/tauedecay
                elseif (Ne+Np) < cc <= (Ne+Np+Ns)
                    I_ext[cc]+= js0/tauedecay
                else
                    I_ext[cc]+= jv0/tauedecay
                end
            end
            ###UPDATE Current BECAUSE OF POISSON INPUT END###


            ###NEURON DYNAMICS
            if t > (lastSpike[cc] + taurefrac) #only after refractory period

                ###CURRENT DYNAMICS####
                #forward euler
                Ie[cc] += -dt*Ie[cc]/tauedecay;
                Ip[cc] += -dt*Ip[cc]/taupdecay;
                Is[cc] += -dt*Is[cc]/tausdecay;
                Iv[cc] += -dt*Iv[cc]/tauvdecay;

                I_ext[cc] += -dt*I_ext[cc]/tauedecay;
                ###CURRENT DYNAMICS END###

                ###LIF NEURONS###
                #forward euler
                if cc <= Ne #excitatory neuron
                    dv =  - v[cc]/taue + Ie[cc] - Ip[cc] - Is[cc] +  I_ext[cc];
                    v[cc] += dt*dv;
                    if v[cc] > vth_e
                        spiked[cc] = true
                    end

                elseif Ne < cc <= (Ne+Np) #pv neurons
                    dv =  -v[cc]/taup + Ie[cc] - Ip[cc] - Is[cc] + I_ext[cc] + I_top[cc]; 
                    v[cc] += dt*dv;
                    if v[cc] > vth_i
                        spiked[cc] = true
                    end
                elseif (Ne+Np) < cc <= (Ne+Np+Ns)#sst neurons
                    dv = -v[cc]/taus + Ie[cc] -Iv[cc] +I_ext[cc] + I_top[cc];
                    v[cc] += dt*dv;
                    if v[cc] > vth_i
                        spiked[cc] = true
                    end
                else #vip neurons
                    dv = -v[cc]/tauv + Ie[cc] -Is[cc] -Ip[cc] +I_ext[cc] + I_top[cc];
                    v[cc] += dt*dv;
                    if v[cc] > vth_i
                        spiked[cc] = true
                    end
                end
                ###LIF NEURONS END###


                ###UPDATE WHEN SPIKE OCCURS
                if spiked[cc] #spike occurred

                    v[cc] = vre; #voltage back to reset potential
                    lastSpike[cc] = t; #record last spike time
                    ns[cc] += 1; #lists number of spikes per neuron

                    if ns[cc] == Nspikes + 10_000*count_add[cc] #if you finished the space, you can make up some more
                        times[cc] = vcat(times[cc], zeros(10_000))
                        count_add[cc] +=1
                    end

                    if t > T_off #only record spikes after stimulation starts, to save space
                        times[cc][ns[cc]] = t; #recording spiking times
                    end

                    if cc <= Ne  #for synaptic updates other than input upon every presynaptic spike
                        # Ie .+= weights[cc,:]/tauedecay
                        @views Ie .+= weights[cc, :] ./ tauedecay
                    elseif Ne < cc<=Np+Ne
                        # Ip .+= weights[cc,:]/taupdecay
                        @views Ip .+= weights[cc, :] ./ taupdecay
                    elseif (Ne+Np) < cc <=(Np+Ne+Ns)
                        # Is .+= weights[cc,:]/tausdecay
                        @views Is .+= weights[cc, :] ./ tausdecay
                    else
                        # Iv .+= weights[cc,:]/tauvdecay
                        @views Iv .+= weights[cc, :] ./ tauvdecay
                    end
                end #end if(spiked)
            end #end if(not refractory)
    
            if ((t < T_plasticity || t > T_off)) && spiked[cc]
                if cc <= Ne #excitatory neuron fired, potentiate i to e synapse -> postsynaptic spike occured
                    if PV_symmetric
                        for dd = (Ne+1):(Ne+Np) #PV
                            if weights[dd,cc] == 0. # zero weight, no synapses, therefore continue 
                                continue
                            end

                            weights[dd,cc] += eta_pv*x[dd]

                            if weights[dd,cc] > jepmax #upper bound
                                weights[dd,cc] = jepmax
                            elseif weights[dd,cc] < jepmin #upper bound
                                weights[dd,cc] = jepmin
                            end
                        end
                        x[cc] += 1
                    end
            
                    for dd = (Ne+Np+1):Ne+Np+Ns #SST first, then E -> hebbian potentiation
                        if (param["range_plast_sst"][1] <= dd <= param["range_plast_sst"][end])
                            if weights[dd,cc] == 0. # zero weight, no synapses, therefore continue
                                continue
                            end
                            weights[dd,cc] += a_pre*y[dd]
                            if weights[dd,cc] > jesmax #upper bound
                                weights[dd,cc] = jesmax
                            elseif weights[dd,cc] < jesmin #upper bound
                                weights[dd,cc] = jesmin
                            end
                        end
                    end
                    y[cc] += 1
            
            
                elseif Ne < cc <= (Ne+Np) #pv neuron fired, modify weight to e neurons ->presynaptic spike occured
                    if PV_symmetric
                        for dd = 1:Ne
                            if weights[cc,dd] == 0.
                                continue
                            end
                            weights[cc,dd] += eta_pv*(x[dd] - 2*r0_pv*tau_ipv)
                            if weights[cc,dd] > jepmax
                                weights[cc,dd] = jepmax
                            elseif weights[cc,dd] < jepmin
                                weights[cc,dd] = jepmin
                            end
                        end
                        x[cc] += 1
                    end
            
                elseif (param["range_plast_sst"][1] <= cc <= param["range_plast_sst"][end]) #sst neuron fired, modify weight to e neurons ->presynaptic spike occured
                    for dd = 1:Ne
                        if weights[cc,dd] == 0.
                            continue
                        end
                        weights[cc,dd] -= a_post*y[dd]
                        if weights[cc,dd] > jesmax
                            weights[cc,dd] = jesmax
                        elseif weights[cc,dd] < jesmin
                            weights[cc,dd] = jesmin
                        end
                    end
                    y[cc] += 1
                end
                ###iSTDP END#
    
                ###tSTDP###
                if cc <= Ne #presynaptic E neurons
                    for dd = 1:Ne #postsynaptic E neurons
                        if weights[cc,dd] == 0. # zero weight, no synapses, therefore continue
                            continue
                        end
                        weights[cc,dd] += -o1[dd]*(A2_minus+A3_minus*r2[cc]) #presynaptic spike occurs
                        weights[cc,dd] += +r1[cc]*(A2_plus +A3_plus*o2[dd]) #postsynaptic spike occurs (no small epsilon, but weights are updated before traces anyway)

                        if weights[cc,dd] > jeemax
                            weights[cc,dd] = jeemax
                        elseif weights[cc,dd] < jeemin ### Bound synaptic weights
                            weights[cc,dd] = jeemin
                        end
                    end
                    #update traces AFTER weight updates
                    r1[cc] +=1 #update presynaptic traces
                    r2[cc] +=1 #update presynaptic traces
                    o1[cc] +=1
                    o2[cc] +=1
                end
                ###tSTDP END###
            end
            
        end #end loop over cells

        #if you wanna save E-I balance
        # if (t > param["T_stim"]) && (stimuli_type >= 16) && (tt % 1000 < 1e-9)
        #     integer = round(Int,tt)  #for printing reasons
        #     parameters_save["Ie_$integer"] = copy(Ie)
        #     parameters_save["Ip_$integer"] = copy(Ip)
        #     parameters_save["Is_$integer"] = copy(Is)
        #     parameters_save["Iv_$integer"] = copy(Iv)
        #     parameters_save["I_ext_$integer"] = copy(I_ext)
        # end


        if param["save_weights"] && (tt % round(Int, t_weightsave/dt) == 0)
            integer = round(Int,t)  #for printing reasons
            # weight_matrix_save["$integer"] = copy(sparse(weights[Ne - Ne_not_in_assemblies+1:Ne,Ne - Ne_not_in_assemblies+1:Ne])) #only save E to E weights, and in sparse format to save space
            weight_matrix_save["$integer"] = copy(sparse(weights[1:Ne,1:Ne])) #only save E to E weights, and in sparse format to save space
        end
    end #end loop over time

    #at the end of the simulation print some useful information
    print("\r")
    #println("mean excitatory synaptic weight: ",mean(weights[1:Ne,1:Ne])," nS") #so far includes zero synapses, so multiply by 10 (approx)
    println("mean excitatory firing rate: ",mean(ns[1:Ne]/(T/1000))," Hz")
    println("mean pv firing rate: ",mean(ns[(Ne+1):Ne+Np]/(T/1000))," Hz")
    println("mean sst firing rate: ",mean(ns[(Ne+Np+1):(Ne+Np+Ns)]/(T/1000))," Hz")
    println("mean vip firing rate: ",mean(ns[(Ne+Np+Ns+1):(Ncells)]/(T/1000))," Hz")

    if param["save_weights"]
        # JLD.save(saving_directory * "weights" * description_save * ".jld", weight_matrix_save)
        robust_save(JLD.save, saving_directory * "weights" * description_save * ".jld", weight_matrix_save)
    end

    if param["save_spikes"]
        temp = JLD.load(name_dictio)
        for cc=1:Ncells
            indices = findall(x -> x == 0.0, times[cc]);
            deleteat!(times[cc], indices)
            temp["$(cc)"] = vcat(temp["$(cc)"],copy(times[cc]))
        end
        # JLD.save(name_dictio,temp)
        robust_save(JLD.save, name_dictio, temp)

        param["T_event"] = 3_000 # Tells you how big is the window you want to take (N.B. I'm always saving 8_000(0) timesteps after T_stim)  #you have 4 seconds, only the first second is before stimulation
        param["T_beforeT_stim"] = 1_000 #tells you how much before and after the event you are saving

        # spikes = raw_to_spikes(name_dictio,param["Ncells"])
        # T_roof = ceil(Int,maximum(spikes))
        # spiking_activity = spiketime_to_spikeraster(spikes,param["Ncells"],T_roof);
        # data = np.asarray(spiking_activity)
        # np.save(saving_directory * "frozen_spikes_python" * param["description_save"] * ".npy",data)
        # robust_save(np.save, saving_directory * "frozen_spikes_python" * param["description_save"] * ".npy", data)
    end 

    #Input parameters
    robust_save(JLD.save, saving_directory * "parameters/" * "parameters" * description_save * ".jld", param)
    # JLD.save(saving_directory * "parameters/" * "parameters" * description_save * ".jld",param)

    # JLD.save(saving_directory * "parameters_results/" * "produced_parameters" * description_save * ".jld", parameters_save) #assembly time etc

    #Print provided outputs
    println("Provided output: ")
    println(saving_directory * "spikes" * description_save)
    # println(saving_directory * "weights" * description_save)
    println(saving_directory * "parameters/" * "parameters" * description_save)
end

###Parameters to vary###
function parameters_mod_mixed(percentage_dis_inh, zzz, location_weights_name)
    name = "_mixed_"

    percentage_dis_inh_perc = Int(percentage_dis_inh * 100)
    description_save = "$(percentage_dis_inh_perc)" * name * "$(zzz)" * ".jld"
    paramm = JLD.load(location_weights_name * "parameters/" * "input_parameters_mixed_" * description_save)

    ### Plasticity mechanisms ###
    save_weights= true #want to save weights   BECAUSE THERE'S NO PLASTICITY ON
    save_spikes=true #want to save spikes
                    #N.B. Luca Mazzucato with means variance across neurons, not across time

    Ne_not_in_assemblies = 1_000
    T_modulation = 100

    N_trials = 240 #number of times you will stimulate each cluster (so total stimulation time is N_trials * Npop * (stim_time + gap_time))
    train_start = T_modulation #when you start stimulating (so you have 1s of stimulation, then 1s of gap, then 1s of stimulation, etc.)
    # stim_time = 400
    stim_time = 200
    gap_time = 400
    t_weightsave = 20_000 #save weights every t_weightsave ms
    stim_rate= 5.0 #additional input during training in kHz

    Nspikes = Int(8_000)

    T_off =  paramm["Npop"] * N_trials * (stim_time + gap_time) + T_modulation + 100 #ms simulation time
    T_plasticity = T_off

    T = T_off + 10_000

    n_percentage_at_1s = 100 # %

    range_plast_sst = collect(1+paramm["Ne"]+paramm["Np"]:round(Int,(paramm["Ne"]+paramm["Np"])+paramm["Ns"]*percentage_dis_inh)) #for SST

    paramm["N_trials"] = N_trials
    paramm["train_start"] = train_start
    paramm["stim_time"] = stim_time
    paramm["gap_time"] = gap_time
    paramm["stim_rate"] = stim_rate
    paramm["t_weightsave"] = t_weightsave
    paramm["Ne_not_in_assemblies"] = Ne_not_in_assemblies
    paramm["pattern_completion_number"] = paramm["Nmaxmembers"]
    paramm["T_plasticity"] = T_plasticity
    paramm["n_seconds_tomaximum"] = 100/n_percentage_at_1s
    paramm["save_weights"] = save_weights
    paramm["save_spikes"] = save_spikes
    paramm["Nspikes"] = Nspikes
    paramm["T"] = T
    paramm["T_modulation"] = T_modulation
    paramm["T_off"] = T_off

    paramm["percentage_dis_inh"] = percentage_dis_inh
    paramm["range_plast_sst"] = range_plast_sst
    paramm["zz_original"] = zzz
    paramm["name"] = name
    return paramm
end

function robust_save(save_func, path, data; max_retries=10)
    for attempt = 1:max_retries
        try
            save_func(path, data)
            return # Success, exit the function
        catch e
            if attempt == max_retries
                println("Failed to save $path after $max_retries attempts.")
                rethrow(e)
            end
            # Calculate a random sleep time between 1 and 2^attempt seconds
            sleep_time = rand() * (2 ^ min(attempt, 6)) 
            println("NAS busy. Retrying save for $path in $(round(sleep_time, digits=2)) seconds (Attempt $attempt)...")
            sleep(sleep_time)
        end
    end
end

# All simulation data lives under this base directory -- edit this one line to relocate.
BASE_DATA = "/home/ge74coy/mnt/nasgroup/labmembers/fabioveneto/metastability_project_overall/"
location_weights_name = BASE_DATA * "Fig5_training/"
saving_directory = BASE_DATA * "Fig5/learning_task/rearranging/"
for parameter in parameter_values
    # Split the parameter values by commas
    parsed_parameters = split(parameter, ",")
    parsed_arguments = []
    for parsed_parameter in parsed_parameters
        parsed_parameter = strip(parsed_parameter)
        if parsed_parameter == "true"
            parsed_value = true
        elseif parsed_parameter == "false"
            parsed_value = false
        else
            parsed_value = try
                parse(Int, parsed_parameter)
            catch
                try
                    parse(Float64, parsed_parameter)
                catch
                    parsed_parameter #if it is a string then goes here
                    #error("Invalid parameter value: $parsed_parameter")
                end
            end
        end
        push!(parsed_arguments, parsed_value)
    end
    push!(parsed_arguments, location_weights_name)
    push!(parsed_arguments, saving_directory)
    println("Parameter values:", parsed_arguments)
    # Call the sim function with the parsed parameters
    sim(parsed_arguments...)
end