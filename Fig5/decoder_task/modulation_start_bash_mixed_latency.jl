using PyCall, Conda, Distributions, Random, Statistics, SparseArrays, Plots, JLD, InvertedIndices,  NaNStatistics, LaTeXStrings, Base.Threads, CSV, DataFrames
np = pyimport("numpy")
include(joinpath(@__DIR__, "..", "..", "utils.jl"));
#  julia Fig5/decoder_task/modulation_start_bash_mixed_latency.jl "<comma-separated parameter line>"
################################################################################

parameter_values = ARGS

function sim(zz,re,rp,rs,rv,xx,percentage_dis_inh, plastic_group,stimuli_type,target_mod, location_weights_name, saving_directory) #runs simulation given weight matrix and subpopulations
    weight_time = 570_000

    param = parameters_mod_mixed(percentage_dis_inh, zz, location_weights_name)

    # parameter_file = "missing_files_start_bash_both.txt"
    #For really common variables, I'll transform Dict to variables
    Ne = param["Ne"]
    Np = param["Np"]
    Ns = param["Ns"]
    Ncells = param["Ncells"]
    T = param["T"]
    dt=param["dt"]

    #Save the new variables introduced
    param["stimuli_type"] = stimuli_type #assembly stimulated
    param["weight_time"] = weight_time
    param["re"] = re
    param["rp"] = rp
    param["rs"] = rs
    param["rv"] = rv
    param["xx"] = xx

    fid = JLD.load(location_weights_name * "weights_mixed_single_mixed_$(Int(percentage_dis_inh*100))" * param["name"] * "$(zz)" * ".jld")
    weights = Matrix(fid["$(weight_time)"])

    produced_param = JLD.load(location_weights_name * "parameters/" * "produced_parameters_mixed_$(Int(percentage_dis_inh*100))" * param["name"] * "$(zz)" * ".jld")

    Ie = produced_param["Ie_$(weight_time)"]
    Is = produced_param["Is_$(weight_time)"]
    Ip = produced_param["Ip_$(weight_time)"]
    Iv = produced_param["Iv_$(weight_time)"]
    I_ext = produced_param["I_ext_$(weight_time)"]
    v = produced_param["v_$(weight_time)"]
    x = produced_param["x_$(weight_time)"]
    y = produced_param["y_$(weight_time)"]
    r1 = produced_param["r1_$(weight_time)"]
    r2 = produced_param["r2_$(weight_time)"]
    o1 = produced_param["o1_$(weight_time)"]
    o2 = produced_param["o2_$(weight_time)"]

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
    
    println(location_weights_name * "parameters/" * "produced_parameters_mixed_$(Int(percentage_dis_inh*100))" * param["name"] * "$(zz)" * ".jld")
    
    ###initialisation###
    times = []
    for cc=1:Ncells
        push!(times,zeros(param["Nspikes"]))
    end
    ns = zeros(Int,Ncells) #spike recording for each neuron (accumulated number of spikes for each neuron)

    I_top= zeros(Ncells) 
   
    if param["rv"] != 0
        range_rerv = Ne+Np+Ns+1:Ncells
        rchange = param["rv"] * param["jv0"] * param["r_ext"]
    elseif param["re"] !=0 
        range_rerv = 1:Ne
        rchange = param["re"] * param["je0"] * param["r_ext"]
    elseif param["rs"] !=0 
        if plastic_group == 0 #false means you stimulate the entire SST population
            range_rerv = Ne+Np+1:Ne+Np+Ns
        elseif plastic_group == 1 #you stimulate ONLY the plastic connections
            range_rerv = param["range_plast_sst"]
        elseif plastic_group == 2 #you stimulate ONLY the static connections
            difference_set = setdiff(Set(Ne+Np+1:Ne+Np+Ns), Set(param["range_plast_sst"]))
            range_rerv = sort(collect(difference_set))
        end
        rchange = param["rs"] * param["js0"] * param["r_ext"]
    elseif param["rp"] !=0 
        range_rerv = Ne+1:Ne+Np
        rchange = param["rp"] * param["jp0"] * param["r_ext"]
    else
        range_rerv = 0
        rchange = 0
    end

    if param["rs"] != 0 && param["rv"] != 0
        rchange = param["rs"] * param["js0"] * param["r_ext"]
        range_rerv = Ne+Np+1:Ncells
    end

    param["mu_neuron"] = 0  #parameters that change the distribution across neurons
    param["sigma_neuron"] = rchange
    param["theta_time"] = 0 #fixed parameters that decide the level of fluctuatation over time
    param["sigma_time"] = 0

    gaussian_mu = rand(Normal(param["mu_neuron"],param["sigma_neuron"]),range_rerv[end] - range_rerv[1]+1)

    num_ass = round(Int,stimuli_type) #NORMAL WAY TO DO IT
    param["num_ass"] = num_ass
    indices_sample_procedure = shuffle!(collect(param["Nmaxmembers"]*(param["num_ass"]-1)+1:param["Nmaxmembers"]*(param["num_ass"])))

    # update_process_list = ornstein_uhlenbeck_process.(gaussian_mu, param["theta_time"], param["sigma_time"], param["dt"])

    rx=ones(Ncells) .* param["r_ext"] #input rates

    if param["save_weights"]
        weight_matrix_save = Dict()
    end

    lastSpike = zeros(Ncells) #will record last spike time for each neuron

    Nsteps = round(Int,T/dt) #timesteps for simulation
    inormalize = round(Int,param["dtnormalize"]/dt) #homeostatic normalisation every inormalised step

    r_str = replace("$re" * "_" * "$rp" * "_" * "$rs" * "_" * "$rv","."=>"")

    #count_add = 0
    ns_prev = zeros(Int64,Ncells)
    tt_prev = 0

    if stimuli_type <= param["Npop"]
        description_save = "from_active_mixed_$(Int(percentage_dis_inh*100))_$(xx)_" * r_str * param["name"] * "stimuli_$(stimuli_type)_$(plastic_group)"
    else
        description_save = "from_active_outside_mixed_$(Int(percentage_dis_inh*100))_$(xx)_" * r_str * param["name"] * "stimuli_$(stimuli_type)_$(plastic_group)"
    end

    param["description_save"] = description_save
    saving_directory *= target_mod * "/"
    mkpath(saving_directory * "parameters/")

    name_dictio = saving_directory * "frozen_spikes" * param["description_save"] * ".jld"
    if param["save_spikes"]
        spikes_dict = Dict()
        for cc=1:Ncells #initialization of keys
            spikes_dict["$(cc)"] = 0
        end
        JLD.save(name_dictio,spikes_dict)
    end 

    ######BEGIN MAIN SIMULATION LOOP######
    println("starting simulation")
    for tt = 1:Nsteps #loop over time
        ###PROGRESS###
        if mod(tt,Nsteps/10) == 1  #print percent complete
            println("\r",round(Int,100*tt/Nsteps))

            println("mean excitatory firing rate: ",mean((ns[1:Ne] .- ns_prev[1:Ne])/((tt - tt_prev)/10000))," Hz")
            println("mean pv firing rate: ",mean((ns[Ne+1:Ne+Np] .- ns_prev[Ne+1:Ne+Np])/((tt - tt_prev)/10000))," Hz")
            println("mean sst firing rate: ",mean((ns[Ne+Np+1:Ne+Np+Ns] .- ns_prev[Ne+Np+1:Ne+Np+Ns])/((tt - tt_prev)/10000))," Hz")
            println("mean vip firing rate: ",mean((ns[Ne+Np+Ns+1:Ncells] .- ns_prev[Ne+Np+Ns+1:Ncells])/((tt - tt_prev)/10000))," Hz")
            ns_prev = copy(ns)
            tt_prev = copy(tt)
        end
        ###END PROGRESS###


        ###BIOLOGICAL TIME
        t = dt*tt
        ###END BIOLOGICAL TIME

        ###POISSON INPUT###
        INP = (rand(Uniform(),Ncells) .<= rx.*dt)::BitVector  #creating a train of inputs. if rx.*dt is clse to 1 (it means the stimulation frequency is high), high change that the 
        #the external input rx will create an input current INP
        ###POISSON INPUT END###
    
        ###HOMEOSTATIC NORMALISATION###
        if (mod(tt,inormalize) == 0) && ((t < param["T_plasticity"] || t > param["T_off"])) #excitatory synaptic normalisation
            for cc = 1:Ne
                sumwee = sum(weights[1:Ne,cc])
                cond = weights[1:Ne,cc] .> 0.
                weights[1:Ne,cc] .-= ((sumwee-sumwee0[cc])/Nee[cc]) .* cond
                weights[findall((weights[1:Ne,cc] .< param["jeemin"]) .*cond),cc] .= param["jeemin"]
                weights[findall((weights[1:Ne,cc] .> param["jeemax"]) .*cond),cc] .= param["jeemax"]
            end
        end
        ###END HOMEOSTATIC NORMALISATION###
        if t == param["T_stim"]
            println("Stimulation Start...")
        end

        if (t >= param["T_stim"])
            rx[indices_sample_procedure[1:param["pattern_completion_number"]]] .= ramping_up_value(tt,param["T_stim"],param["n_seconds_tomaximum"],param["r_ext"])
        end

        ###START UPDATING EVERY NEURON DURING THIS TIMESTEP####
        spiked = falses(Ncells) #spike occurence

        if (t == param["T_modulation"])
            if range_rerv != 0
                I_top[range_rerv] += gaussian_mu #to avoid transients at the beginning
            end
        end

        for cc = 1:Ncells
            ###plasticity detectors, forward euler###
            if (t < param["T_plasticity"] || t > param["T_off"])
                x[cc] += -dt*x[cc]/param["tau_ipv"] #inhibitory traces
                y[cc] += -dt*y[cc]/param["tau_isst"] #inhibitory traces
                o1[cc] += -dt*o1[cc]/param["tau_minus"] #triplet terms
                o2[cc] += -dt*o2[cc]/param["tau_y"]
                r1[cc] += -dt*r1[cc]/param["tau_plus"]
                r2[cc] += -dt*r2[cc]/param["tau_x"]
            end
            ###UPDATE CUrrent BECAUSE OF POISSON INPUT###
            #for input spike trains
            if INP[cc]
                if cc <= Ne
                    I_ext[cc]+= param["je0"]/param["tauedecay"]
                elseif Ne < cc <= (Ne+Np)
                    I_ext[cc]+= param["jp0"]/param["tauedecay"]
                elseif (Ne+Np) < cc <= (Ne+Np+Ns)
                    I_ext[cc]+= param["js0"]/param["tauedecay"]
                else
                    I_ext[cc]+= param["jv0"]/param["tauedecay"]
                end
            end
            ###UPDATE Current BECAUSE OF POISSON INPUT END###

            ###NEURON DYNAMICS
            if t > (lastSpike[cc] + param["taurefrac"]) #only after refractory period
                ###CURRENT DYNAMICS####
                #forward euler
                Ie[cc] += -dt*Ie[cc]/param["tauedecay"];
                Ip[cc] += -dt*Ip[cc]/param["taupdecay"];
                Is[cc] += -dt*Is[cc]/param["tausdecay"];
                Iv[cc] += -dt*Iv[cc]/param["tauvdecay"];

                I_ext[cc] += -dt*I_ext[cc]/param["tauedecay"];
                ###CURRENT DYNAMICS END###

                ###LIF NEURONS###
                #forward euler
                if cc <= Ne #excitatory neuron
                    dv =  - v[cc]/param["taue"] + Ie[cc] - Ip[cc] - Is[cc] +  I_ext[cc] + I_top[cc];
                    v[cc] += dt*dv;
                    if v[cc] > param["vth_e"]
                        spiked[cc] = true
                    end

                elseif Ne < cc <= (Ne+Np) #pv neurons
                    dv =  -v[cc]/param["taup"] + Ie[cc] - Ip[cc] - Is[cc] + I_ext[cc] + I_top[cc]; 
                    v[cc] += dt*dv;
                    if v[cc] > param["vth_i"]
                        spiked[cc] = true
                    end
                elseif (Ne+Np) < cc <= (Ne+Np+Ns)#sst neurons
                    dv = -v[cc]/param["taus"] + Ie[cc] -Iv[cc] +I_ext[cc] + I_top[cc];
                    v[cc] += dt*dv;
                    if v[cc] > param["vth_i"]
                        spiked[cc] = true
                    end
                else #vip neurons
                    dv = -v[cc]/param["tauv"] + Ie[cc] -Is[cc] -Ip[cc] +I_ext[cc] + I_top[cc];
                    v[cc] += dt*dv;
                    if v[cc] > param["vth_i"]
                        spiked[cc] = true
                    end
                end
                ###LIF NEURONS END###

                ###UPDATE WHEN SPIKE OCCURS
                if spiked[cc] #spike occurred
                    v[cc] = param["vre"]; #voltage back to reset potential
                    lastSpike[cc] = t; #record last spike time
                    ns[cc] += 1; #lists number of spikes per neuron

                    if ns[cc] == param["Nspikes"] #if you finished the space, you can make up some more
                        temp = JLD.load(name_dictio)
                        temp["$(cc)"] = vcat(temp["$(cc)"],copy(times[cc]))
                        try 
                            JLD.save(name_dictio,temp)
                        catch
                            # value = copy(name_dictio)
                            # file = open(parameter_file, "a")
                            # write(file, "$value\n")
                            # close(file)
                            println("Error in saving file, to be redone")
                            return 0
                        end
                        times[cc] = zeros(param["Nspikes"])
                        ns[cc] = 1
                    end
                    times[cc][ns[cc]] = t; #recording spiking times

                    if cc <= Ne  #for synaptic updates other than input upon every presynaptic spike
                        Ie .+= weights[cc,:]/param["tauedecay"]
                    elseif Ne < cc<=Np+Ne
                        Ip .+= weights[cc,:]/param["taupdecay"]
                    elseif (Ne+Np) < cc <=(Np+Ne+Ns)
                        Is .+= weights[cc,:]/param["tausdecay"]
                    else
                        Iv .+= weights[cc,:]/param["tauvdecay"]
                    end
                end #end if(spiked)
            end #end if(not refractory)
    
            if ((t < param["T_plasticity"] || t > param["T_off"])) && spiked[cc]
                if cc <= Ne #excitatory neuron fired, potentiate i to e synapse -> postsynaptic spike occured
                    if param["PV_symmetric"]
                        for dd = (Ne+1):(Ne+Np) #PV
                            if weights[dd,cc] == 0. # zero weight, no synapses, therefore continue 
                                continue
                            end
                            weights[dd,cc] += param["eta_pv"]*x[dd]

                            if weights[dd,cc] > param["jepmax"] #upper bound
                                weights[dd,cc] = param["jepmax"]
                            elseif weights[dd,cc] < param["jepmin"] #upper bound
                                weights[dd,cc] = param["jepmin"]
                            end
                        end
                        x[cc] += 1
                    end
            
                    
                    for dd = (Ne+Np+1):Ne+Np+Ns #SST first, then E -> hebbian potentiation
                        if (param["range_plast_sst"][1] <= dd <= param["range_plast_sst"][end])
                            if weights[dd,cc] == 0. # zero weight, no synapses, therefore continue
                                continue
                            end
                            weights[dd,cc] += param["a_pre"]*y[dd]
                            if weights[dd,cc] > param["jesmax"] #upper bound
                                weights[dd,cc] = param["jesmax"]
                            elseif weights[dd,cc] < param["jesmin"] #upper bound
                                weights[dd,cc] = param["jesmin"]
                            end
                        end
                    end
                    y[cc] += 1
            
            
                elseif Ne < cc <= (Ne+Np) #pv neuron fired, modify weight to e neurons ->presynaptic spike occured
                    if param["PV_symmetric"]
                        for dd = 1:Ne
                            if weights[cc,dd] == 0.
                                continue
                            end
                            weights[cc,dd] += param["eta_pv"]*(x[dd] - 2*param["r0_pv"]*param["tau_ipv"])
                            if weights[cc,dd] > param["jepmax"]
                                weights[cc,dd] = param["jepmax"]
                            elseif weights[cc,dd] < param["jepmin"]
                                weights[cc,dd] = param["jepmin"]
                            end
                        end
                        x[cc] += 1
                    end
            
                elseif (param["range_plast_sst"][1] <= cc <= param["range_plast_sst"][end]) #sst neuron fired, modify weight to e neurons ->presynaptic spike occured
                    for dd=1:Ne
                        if weights[cc,dd] == 0.
                            continue
                        end
                        weights[cc,dd] -= param["a_post"]*y[dd]
                        if weights[cc,dd] > param["jesmax"]
                            weights[cc,dd] = param["jesmax"]
                        elseif weights[cc,dd] < param["jesmin"]
                            weights[cc,dd] = param["jesmin"]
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
                        weights[cc,dd] += -o1[dd]*(param["A2_minus"]+param["A3_minus"]*r2[cc]) #presynaptic spike occurs
                        weights[cc,dd] += +r1[cc]*(param["A2_plus"] +param["A3_plus"]*o2[dd]) #postsynaptic spike occurs (no small epsilon, but weights are updated before traces anyway)

                        if weights[cc,dd] > param["jeemax"]
                            weights[cc,dd] = param["jeemax"]
                        elseif weights[cc,dd] < param["jeemin"] ### Bound synaptic weights
                            weights[cc,dd] = param["jeemin"]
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

        if param["save_weights"] && (t % t_weightsave == 0)
            integer = round(Int,t)  #for printing reasons
            weight_matrix_save["$integer"] = copy(sparse(weights))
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
        JLD.save(saving_directory * "plastic_weights"* description_save * ".jld", weight_matrix_save)
    end

    if param["save_spikes"]
        temp = JLD.load(name_dictio)
        for cc=1:Ncells
            indices = findall(x -> x == 0.0, times[cc]);
            deleteat!(times[cc], indices)
            temp["$(cc)"] = vcat(temp["$(cc)"],copy(times[cc]))
        end
        JLD.save(name_dictio,temp)

        param["T_event"] = 3_000 # Tells you how big is the window you want to take (N.B. I'm always saving 8_000(0) timesteps after T_stim)  #you have 4 seconds, only the first second is before stimulation
        param["T_beforeT_stim"] = 1_000 #tells you how much before and after the event you are saving

        spikes = raw_to_spikes(name_dictio,param["Ncells"])
        T_roof = ceil(Int,maximum(spikes))
        spiking_activity = spiketime_to_spikeraster(spikes,param["Ncells"],T_roof);
        if stimuli_type <= param["Npop"]
            data = spiking_activity[1:param["Ne"] - param["Ne_not_in_assemblies"],(param["T_stim"] - param["T_beforeT_stim"])*10:(param["T_stim"] + param["T_event"])*10] #record 3_000 before and 5_000 after
        else
            data = spiking_activity[1:param["Ne"],param["T_stim"]*10:param["T_stim_off"]*10] #record 3_000 before and 5_000 after
        end
        data = np.asarray(data)
        np.save(saving_directory * "frozen_spikes_mixed_python" * param["description_save"] * ".npy",data)
    end 
    #Input parameters
    JLD.save(saving_directory * "parameters/" * "parameters" * description_save * ".jld",param)

    #Print provided outputs
    println("Provided output: ")
    println(saving_directory * "spikes" * description_save)
    println(saving_directory * "weights" * description_save)
    println(saving_directory * "parameters/" * "parameters" * description_save)
end

###Parameters to vary###
function parameters_mod_mixed(percentage_dis_inh, zzz, location_weights_name)
    name="_mixed_"

    percentage_dis_inh_perc = Int(percentage_dis_inh * 100)
    description_save = "$(percentage_dis_inh_perc)" * name * "$(zzz)" * ".jld"
    paramm = JLD.load(location_weights_name * "parameters/" * "input_parameters_mixed_" * description_save)

    ### Plasticity mechanisms ###
    save_weights= false #want to save weights   BECAUSE THERE'S NO PLASTICITY ON
    save_spikes=true #want to save spikes
                    #N.B. Luca Mazzucato with δvar means variance across neurons, not across time

    Nspikes = Int(2_000)
    T=12_000#ms simulation time

    T_modulation= 1_000
    T_stim= 2_000
    # T_stim_off = T_stim + 1_000
    T_stim_off = T
    T_off = T
    T_plasticity = 100

    n_percentage_at_1s = 100 # %

    if percentage_dis_inh == 0.75
        # percentage_dis_inh = 0.75 #meaning 75% DisNet, 25% Inhnet
        folder_network = "75_25/"
    elseif percentage_dis_inh == 0.25
        # percentage_dis_inh = 0.25 #meaning 25% DisNet, 75% Inhnet
        folder_network = "25_75/"
    elseif percentage_dis_inh == 0.5
        # percentage_dis_inh = 0.5 #meaning 50% DisNet, 50% Inhnet
        folder_network = "50_50/"
    end

    range_plast_sst = collect(1+paramm["Ne"]+paramm["Np"]:round(Int,(paramm["Ne"]+paramm["Np"])+paramm["Ns"]*percentage_dis_inh)) #for SST

    paramm["T_plasticity"] = T_plasticity
    paramm["T_stim"] = T_stim
    paramm["T_stim_off"] = T_stim_off
    paramm["n_seconds_tomaximum"] = 100/n_percentage_at_1s
    paramm["Ne_not_in_assemblies"] = 1000
    paramm["pattern_completion_number"] = paramm["Nmaxmembers"]
    paramm["percentage_dis_inh"] = percentage_dis_inh
    paramm["range_plast_sst"] = range_plast_sst
    paramm["save_weights"] = save_weights
    paramm["save_spikes"] = save_spikes
    paramm["Nspikes"] = Nspikes
    paramm["T"] = T
    paramm["T_modulation"] = T_modulation
    paramm["T_off"] = T_off

    paramm["zz_original"] = zzz
    paramm["name"] = name

    return paramm
end


# All simulation data lives under this base directory -- edit this one line to relocate.
BASE_DATA = "/home/ge74coy/mnt/nasgroup/labmembers/fabioveneto/metastability_project_overall/"
location_weights_name = BASE_DATA * "Fig5_training/"
saving_directory = BASE_DATA * "Fig5/decoder_task/"
# Example usage of parameter values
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