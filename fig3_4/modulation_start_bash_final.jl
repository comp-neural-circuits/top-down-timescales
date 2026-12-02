using Distributions, Random, Statistics, SparseArrays, Plots, JLD, InvertedIndices,  NaNStatistics, LaTeXStrings, Base.Threads, CSV, DataFrames
include(joinpath(@__DIR__, "..", "utils.jl"));
#    julia --project=. fig3_4/modulation_start_bash_final.jl "<comma-separated parameter line>"
################################################################################

parameter_values = ARGS

function sim(zz,re,rp,rs,rv,xx,SST_hebb, location_weights_name, saving_directory) #runs simulation given weight matrix and subpopulations
    weight_time = 570_000 #usually I save at this time step
    mkpath(saving_directory * "parameters/")

    param = parameters_mod(zz,SST_hebb, location_weights_name)

    # parameter_file = saving_directory + "missing_files_start_bash.txt"

    #For really common variables, I'll transform Dict to variables
    Ne = param["Ne"]
    Np = param["Np"]
    Ns = param["Ns"]
    Ncells = param["Ncells"]
    T = param["T"]
    dt=param["dt"]

    #Save the new variables introduced
    param["weight_time"] = weight_time
    param["re"] = re
    param["rp"] = rp
    param["rs"] = rs
    param["rv"] = rv
    param["xx"] = xx

    fid = JLD.load(location_weights_name * "weights_single" * param["name"] * "$(zz)" * ".jld")
    weights = Matrix(fid["$(weight_time)"])

    produced_param = JLD.load(location_weights_name * "parameters/" * "produced_parameters" * param["name"] * "$(zz)" * ".jld")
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

    println("Used inputs: " * location_weights_name * "parameters/" * "weights" * param["name"] * "$(zz)" * ".jld")
    
    ###initialisation###
    times = []
    for cc=1:Ncells
        push!(times,zeros(param["Nspikes"]))
    end
    ns = zeros(Int,Ncells) #spike recording for each neuron (accumulated number of spikes for each neuron)

    #setting OU process
    I_top= zeros(Ncells) 
    if param["rv"] != 0
        range_rerv = Ne+Np+Ns+1:Ncells
        rchange = param["rv"] * param["jv0"] * param["r_ext"]
    elseif param["re"] !=0 
        range_rerv = 1:Ne
        rchange = param["re"] * param["je0"] * param["r_ext"]
    elseif param["rs"] !=0 
        range_rerv = Ne+Np+1:Ne+Np+Ns
        rchange = param["rs"] * param["js0"] * param["r_ext"]
    elseif param["rp"] !=0 
        range_rerv = Ne+1:Ne+Np
        rchange = param["rp"] * param["jp0"] * param["r_ext"]
    else
        range_rerv = 0
        rchange = 0
    end

    param["mu_neuron"] = 0  #parameters that change the distribution across neurons
    param["sigma_neuron"] = rchange
    param["theta_time"] = 0 #fixed parameters that decide the level of fluctuatation over time
    param["sigma_time"] = 0

    gaussian_mu = rand(Normal(param["mu_neuron"],param["sigma_neuron"]),range_rerv[end] - range_rerv[1]+1)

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

    description_save = "_$(xx)_" * r_str * param["name"] * ".jld"

    param["description_save"] = description_save

    name_dictio = saving_directory * "frozen_spikes" * param["description_save"]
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
    
        ###HOMEOSTATIC NORMALISATION###
        if (mod(tt,inormalize) == 0) && ((t < param["T_plasticity"] || t > param["T_off"])) #excitatory synaptic normalisation
            for cc = 1:Ne
                sumwee = sum(weights[1:Ne,cc])
                cond = weights[1:Ne,cc] .> 0.
                weights[1:Ne,cc] .-= ((sumwee-sumwee0[cc])/Nee[cc]) .* cond
                weights[findall((weights[1:Ne,cc] .< param["jeemin"]) .*cond),cc] .= param["jeemin"]
                weights[findall((weights[1:Ne,cc] .> param["jeemax"]) .*cond),cc] .= param["jeemax"]
            end
                #=  same but on same line
                sumwee = sum(weights[1:Ne,1:Ne])
                weights[1:Ne,1:Ne] .-= ((sumwee .-sumwee0[1:Ne]) ./Nee[1:Ne]) .* weights[1:Ne,1:Ne] .> 0.
                weights[findall(weights[1:Ne,1:Ne] .< param["jeemin"])] .= param["jeemin"]
                weights[findall(weights[1:Ne,1:Ne] .> param["jeemax"])] .= param["jeemax"];
                =#
        end
        ###END HOMEOSTATIC NORMALISATION###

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
                            # println("Error in saving file, to be redone")
                            return 0
                        end
                        times[cc] = zeros(param["Nspikes"])
                        ns[cc] = 1
                    end
                    times[cc][ns[cc]] = t; #recording spiking times
                    #=
                    if ns[cc] == param["Nspikes"] + 10_000*count_add #if you finished the space, you can make up some more
                        times = hcat(times, zeros(Ncells,10_000))
                        count_add +=1
                    end
                    times[cc,ns[cc]] = t; #recording spiking times
                    =#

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
    
            if (t < param["T_plasticity"]) && spiked[cc]
                ###iSTDP###
                #I to E#
                #=
                if PV_voltage
                    if Ne < cc <= (Ne+Np)
                        for dd = 1:Ne
                            weights[cc,dd] += x_v[dd]*eta_v*(u_lp[dd] - theta_v)
                        end
                    end
                end                   
                =#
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
            
                    if param["SST_hebb"]
                        for dd = (Ne+Np+1):Ne+Np+Ns #SST first, then E -> hebbian potentiation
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
                        y[cc] += 1
                    end     
            
            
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
            
                elseif (Ne+Np) < cc <= (Ne+Np+Ns) #sst neuron fired, modify weight to e neurons ->presynaptic spike occured
                    if param["SST_hebb"] #first E, then SST - hebbian depression
                        for dd = 1:Ne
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
        JLD.save(saving_directory * "plastic_weights"* description_save, weight_matrix_save)
    end

    if param["save_spikes"]
        temp = JLD.load(name_dictio)
        for cc=1:Ncells
            indices = findall(x -> x == 0.0, times[cc]);
            deleteat!(times[cc], indices)
            temp["$(cc)"] = vcat(temp["$(cc)"],copy(times[cc]))
        end
        JLD.save(name_dictio,temp)
    end 
    
    #Input parameters
    JLD.save(saving_directory * "parameters/" * "parameters" * description_save,param)

    #Print provided outputs
    println("Provided output: ")
    println(name_dictio)
end

###Parameters to vary###
function parameters_mod(zzz, SST_hebb, location_weights_name)
    if SST_hebb
        name="_disnet_"#2' #hebbian pairwise STDP (asymmetric hebbian)
    else
        name="_inhnet_" #no plasticity
    end

    description_save = name * "$(zzz)" * ".jld"
    paramm = JLD.load(location_weights_name * "parameters/" * "input_parameters" * description_save)

    ### Plasticity mechanisms ###
    save_weights= false #want to save weights   BECAUSE THERE'S NO PLASTICITY ON
    save_spikes=true #want to save spikes
                    #N.B. Luca Mazzucato with δvar means variance across neurons, not across time

    Nspikes = Int(10_000)
    T=300_000#ms simulation time
    T_modulation= 1_000
    T_off = T
    T_plasticity = 1

    paramm["T_plasticity"] = T_plasticity
    paramm["save_weights"] = save_weights
    paramm["save_spikes"] = save_spikes
    paramm["Nspikes"] = Nspikes
    paramm["T"] = T
    paramm["T_modulation"] = T_modulation
    paramm["T_off"] = T_off

    paramm["zz_original"] = zzz
    paramm["SST_hebb"] = SST_hebb
    paramm["name"] = name

    return paramm
end


# All simulation data lives under this base directory -- edit this one line to relocate.
BASE_DATA = "/home/ge74coy/mnt/nasgroup/labmembers/fabioveneto/metastability_project_overall/"
location_weights_name = BASE_DATA * "Fig_supp_training/"
saving_directory = BASE_DATA * "Fig2/"
# Example usage of parameter values parsing through the arguments in the command line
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
                    error("Invalid parameter value: $parsed_parameter")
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