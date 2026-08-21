from sklearn.model_selection import StratifiedKFold
import numpy as np
import multiprocessing as mp
from sklearn import svm
from sklearn.metrics import confusion_matrix
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis, QuadraticDiscriminantAnalysis
from scipy import interpolate
from scipy.signal import savgol_filter
from matplotlib import pyplot as plt
import seaborn as sns
import matplotlib.lines as mlines
import scipy.stats as st

nProcesses = 10
nShuffles = 100

color_names_multiple=['grey green', 'reddish grey','green',
             'red',
             'faded green',
             'dusty purple',
             'orange',
             'pink',
             'greyish',
             'mint',
             'clay',
             'light cyan',
             'forest green',
             'pastel purple',
             'salmon',
             'dark brown',
             'lavender',
             'pale green',
             'dark red',
             'gold',
             'dark teal',
             'rust',
             'fuchsia',
             'pale orange',
             'cobalt blue',
             'mahogany',
             'cloudy blue',
             'dark pastel green',
             'dust',
             'electric lime',
             'fresh green',
             'light eggplant',
             'nasty green', 'amber']
 
cc_multiple = sns.xkcd_palette(color_names_multiple)
# save_plots = True

def run_decoding_analysis_fab_alltogether(spike_counts,Y,trial_indices,classifier='LDA',list_of_labels=['disnet_off','disnet_on', 'inhnet_off','inhnet_on']):
    parallel=False; do_shuffle=True
    
    #Y = np.array(trsum.iloc[trial_indices_cond]['orientation'].values).astype(int)
    Y = np.array(Y).astype(int)

    nSpikes_removed = 0
        
    #For decoding results
    nClasses = len(np.unique(Y)); nKfold = 5
    nTrials,nBins,nNeurons = spike_counts.shape
    confusion_mat = np.zeros((len(trial_indices),nKfold,nClasses,nClasses))
    confusion_shf = np.zeros((len(trial_indices),nKfold,nClasses,nClasses))
    confusion_z = np.zeros((len(trial_indices),nKfold,nClasses,nClasses))
    CI95_shf = np.zeros((len(trial_indices),nKfold,2,nClasses,nClasses))
    decoding_weights = np.zeros((len(trial_indices),nKfold,nClasses,nNeurons))
    decoding_weights_z = np.zeros((len(trial_indices),nKfold,nClasses,nNeurons))
    decoding_weights_m_shf = np.zeros((len(trial_indices),nKfold,nClasses,nNeurons))
    decoding_weights_s_shf = np.zeros((len(trial_indices),nKfold,nClasses,nNeurons))
    
    uniq_orientations = list(range(1, 1+nClasses))
    ##===== Loop over behavioral conditions=====##
    for iR,runstr in enumerate(list_of_labels):
        #Get trial indices for condition
        trial_indices_cond = trial_indices[iR]
        
        #Sum spikes in specific window
        X = np.sum(spike_counts[trial_indices_cond],axis=1)
        
        #Get class labels
        #nClasses = len(np.unique(Y))

        #Create cross-validation object
        k_fold = StratifiedKFold(n_splits=nKfold)

        #Run the processes in parallel
        if parallel:
            pool = mp.Pool(processes=min(nProcesses,nKfold))
            processes = []
        results = []

        #Loop over kfolds
        for iK, (train_index, test_index) in enumerate(k_fold.split(trial_indices_cond,Y)):
            if parallel:
                processes.append(pool.apply_async(decode_labels,args=(X,Y,train_index,test_index,uniq_orientations,None,do_shuffle,classifier)))
            else:
                tmp = decode_labels(X,Y,train_index,test_index,uniq_orientations,None,do_shuffle,classifier)
                results.append(tmp)

        #Extract results from parallel kfold processing
        if parallel:
            results = [p.get() for p in processes]
            pool.close()

        #Calculate decoding accuracy per kfold
        for iK,rTuple in enumerate(results):
            kfold_hits = rTuple[0] #size [nClasses x nClasses]
            kfold_shf = rTuple[1]  #size [nShuffles,nClasses x nClasses]
            decoding_weights[iR,iK] = rTuple[2] #nClasses x nNeurons
            decoding_weights_z[iR,iK] = rTuple[3] #nClasses x nNeurons
            decoding_weights_m_shf[iR,iK] = rTuple[4] #nClasses x nNeurons
            decoding_weights_s_shf[iR,iK] = rTuple[5] #nClasses x nNeurons
            
            #Normalize confusion matrix
            confusion_mat[iR,iK] = kfold_hits/np.sum(kfold_hits,axis=1).reshape(-1,1)

            if do_shuffle:
                #Loop through shuffles and normalize
                c_shf = np.zeros((nShuffles,nClasses,nClasses))
                for iS in range(nShuffles):
                    c_shf[iS] = kfold_shf[iS]/np.sum(kfold_shf[iS],axis=1).reshape(-1,1)

                #Calculate z-score for this kfold
                m_shf, s_shf = np.mean(c_shf,axis=0), np.std(c_shf,axis=0)
                confusion_shf[iR,iK] = m_shf
                confusion_z[iR,iK] = (confusion_mat[iR,iK] - m_shf)/s_shf

                #Calculate 95% CI for this kfold
                w = 2.576*s_shf/np.sqrt(nShuffles)
                CI95_shf[iR,iK,0] = m_shf-w
                CI95_shf[iR,iK,1] = m_shf+w

    return (confusion_mat,confusion_shf,confusion_z,CI95_shf,nSpikes_removed, decoding_weights,decoding_weights_z, decoding_weights_m_shf, decoding_weights_s_shf)


def decode_labels(X,Y,train_index,test_index,clabels,X_test=None,shuffle=True,classifier='LDA'):
    
    #Copy training index for shuffle decoding
    train_index_sh = train_index.copy()
    np.random.shuffle(train_index_sh)
    
    #Split data into training and test sets
    if X_test is None:
        #Training and test set are from the same time interval
        X_train = X[train_index,:]
        X_test = X[test_index,:]
    else:
        #Training and test set are from the different time intervals
        X_train = X[train_index,:]
        X_test = X_test[test_index,:]
        
    #Get class labels
    Y_train = Y[train_index]
    Y_test = Y[test_index]

    #How many classes are we trying to classify?
    class_labels,nTrials_class = np.unique(Y,return_counts=True)
    nClasses = len(class_labels)

    #Initialize Classifier
    if classifier == 'LDA':
        clf = LinearDiscriminantAnalysis()
    elif classifier == 'SVM':
        clf = svm.LinearSVC(penalty='l1',dual=False, max_iter=1E6)
    elif classifier == 'QDA':
        clf = QuadraticDiscriminantAnalysis()
        
    #Luca's decoder 
    if (classifier == 'Euclidean_Dist') | (classifier == 'nearest_neighbor'):
        nTrials_test, nNeurons = X_test.shape
        PSTH_train = np.zeros((nClasses,nNeurons))
        #Calculate PSTH templates from training data
        for iStim, cID in enumerate(class_labels):
            pos = np.where(Y_train == cID)[0]
            PSTH_train[iStim] = np.mean(X_train[pos],axis=0)
        
        Y_hat = np.zeros((nTrials_test,),dtype=int)
        for iTrial in range(nTrials_test):
            if classifier == 'Euclidean_Dist':
                #Predict test data by taking the minimum euclidean distance
                dist = [np.sum((X_test[iTrial] - PSTH_train[iStim])**2) for iStim in range(nClasses)]
                Y_hat[iTrial] =  class_labels[np.argmin(dist)]
            else:
                #Predict test data by taking the maximum correlation between the test population vector and training PSTHs
                Rs = [np.corrcoef(PSTH_train[iStim],X_test[iTrial])[0,1] for iStim in range(nClasses)]
                Y_hat[iTrial] =  class_labels[np.argmax(Rs)]
                
        #Get decoding weights
        #???
        decoding_weights = np.zeros((nClasses, nNeurons))
                
    #All other classifiers
    else:
        #Fit model to the training data
        clf.fit(X_train, Y_train)

        #Predict test data
        Y_hat = clf.predict(X_test)
    
        #Get weights
        decoding_weights = clf.coef_

    #Calculate confusion matrix
    kfold_hits = confusion_matrix(Y_test,Y_hat,labels=clabels)
    nClasses, nNeurons = decoding_weights.shape
    
    ##===== Perform Shuffle decoding =====##
    if shuffle:
        kfold_shf = np.zeros((nShuffles,nClasses,nClasses))
        decoding_weights_shf = np.zeros((nShuffles,nClasses,nNeurons))
        
        #Classify with shuffled dataset
        for iS in range(nShuffles):
            #Shuffle training indices
            np.random.shuffle(train_index_sh)
            Y_train_sh = Y[train_index_sh]

            #Initialize Classifier 
            if classifier == 'LDA':
                clf_shf = LinearDiscriminantAnalysis()
            elif classifier == 'QDA':
                clf_shf = QuadraticDiscriminantAnalysis()
            elif classifier == 'SVM':
                clf_shf = svm.LinearSVC(penalty='l1',dual=False,max_iter=1E6) #C=classifier_kws['C']
            
            #"Luca's" decoder 
            if (classifier == 'Euclidean_Dist') | (classifier == 'nearest_neighbor'):
                nTrials_test, nNeurons = X_test.shape
                PSTH_sh = np.zeros((nClasses,nNeurons))
                
                #Calculate PSTH templates from training data
                for iStim, cID in enumerate(class_labels):
                    pos = np.where(Y_train_sh == cID)[0]
                    PSTH_sh[iStim] = np.mean(X_train[pos],axis=0)

                Y_hat = np.zeros((nTrials_test,),dtype=int)
                for iTrial in range(nTrials_test):
                    if classifier == 'Euclidean_Dist':
                        #Predict test data by taking the minimum euclidean distance
                        dist = [np.sum((X_test[iTrial] - PSTH_sh[iStim])**2) for iStim in range(nClasses)]
                        Y_hat[iTrial] =  class_labels[np.argmin(dist)]
                    else:
                        #Predict test data by taking the maximum correlation between the test population vector and training PSTHs
                        Rs = [np.corrcoef(PSTH_sh[iStim],X_test[iTrial])[0,1] for iStim in range(nClasses)]
                        Y_hat[iTrial] =  class_labels[np.argmax(Rs)]
                    
            #All other classifiers
            else:
                #Fit model to the training data
                clf_shf.fit(X_train, Y_train_sh)

                #Predict test data
                Y_hat = clf_shf.predict(X_test)
                
                #Get weights
                decoding_weights_shf[iS] = clf_shf.coef_
                
            #Calculate confusion matrix
            kfold_shf[iS] = confusion_matrix(Y_test,Y_hat,labels=clabels)
            
        #Calculate z-score of decoding weights
        decoding_weights_m_shf = np.mean(decoding_weights_shf,axis=0)
        decoding_weights_s_shf = np.std(decoding_weights_shf,axis=0)
#         decoding_weights_z = (decoding_weights - decoding_weights_m_shf)/decoding_weights_s_shf
        
        decoding_weights_z = np.divide(decoding_weights - decoding_weights_m_shf, decoding_weights_s_shf, out = np.zeros(decoding_weights.shape,dtype=np.float32),where = decoding_weights_s_shf!=0)
   
    else:
        kfold_shf = np.zeros((nClasses,nClasses))
        decoding_weights_shf = np.zeros((1, nClasses, nNeurons))
        decoding_weights_m_shf = np.zeros((nClasses, nNeurons))
        decoding_weights_s_shf = np.zeros((nClasses, nNeurons))
        decoding_weights_z = np.zeros((nClasses, nNeurons))
        
    #Return decoding results
    return kfold_hits, kfold_shf, decoding_weights, decoding_weights_z, decoding_weights_m_shf, decoding_weights_s_shf

def calculate_decoding_latency(decoding_performance_1ms,shf_upperbound_1ms,stop_times_1ms,mMax_dc_cond,max_fraction=1.0,method='both',low_bound=2.5,high_bound=3.5):

    #Find bins that are above chance
    bin_at_XpercentMax = np.where(decoding_performance_1ms > max_fraction*mMax_dc_cond)[0][0]
    bins_above_chance = decoding_performance_1ms > (shf_upperbound_1ms)
    
    #Interval with transient
    transient_window = np.where((stop_times_1ms > low_bound) & (stop_times_1ms < high_bound))[0]
    bin_at_transientMax = transient_window[np.argmax(decoding_performance_1ms[transient_window])]

    firstBin = np.nan

    #Get two measures of latency: 
    #1) When did the decoding trace rise above chance for more than 50ms
    for iB,bBool in enumerate(bins_above_chance):
        if iB > bin_at_transientMax: break
#         if (all(bins_above_chance[iB:(iB+25)])) & (stop_times_1ms[iB] > 0):  & (np.sum(bins_above_chance[iB:(iB+50)])/50 > 0.75)
        if (all(bins_above_chance[iB:(iB+75)]))  & (~bins_above_chance[iB-1]) & (bins_above_chance[iB]): # & (stop_times_1ms[iB] > 0.025):
            firstBin = stop_times_1ms[iB]*1E3
            break

    indy = np.array([])
    if method == 'both':
        #2) Average rise time difference between the decoding transients    
        for iB,bBool in enumerate(bins_above_chance):
            if iB > bin_at_transientMax: break
#             if (all(bins_above_chance[iB:(iB+10)])) & (stop_times_1ms[iB] > 0): & (np.sum(bins_above_chance[iB:(iB+50)])/50 > 0.75) 
            if (all(bins_above_chance[iB:(iB+75)]))  & (~bins_above_chance[iB-1]) & (bins_above_chance[iB]): # & (stop_times_1ms[iB] > 0.025): 
                indy = np.arange(iB,bin_at_XpercentMax+1)
                indy = [x for x in indy if x >= (low_bound+1)*1000] #1000ms = 1s
                indy = [x for x in indy if x <= high_bound*1000]
                if len(indy) <= 10:
                    indy = np.arange(iB,bin_at_transientMax+1)
                break

    if len(indy) == 0:
        xy_coords = np.nan
        decIntervals = np.nan
        return decIntervals, xy_coords, firstBin

    #Create a vector of decoding times at which the decoding became significant to 80% of the max decoding between the 2 conditions
    decIntervals = np.linspace(stop_times_1ms[iB]-0.0005,stop_times_1ms[bin_at_XpercentMax],100)
    
    #Get the decoding values at these time points
    fn = interpolate.interp1d(stop_times_1ms[indy],decoding_performance_1ms[indy],bounds_error=False,fill_value='extrapolate')
    decoding_values = fn(decIntervals)
    xy_coords = np.array((decIntervals,decoding_values)).T
    return decIntervals, xy_coords, firstBin

def analyze_decoding_timecourse_fab_multiple_only(dc_hits_tc,shf_hits_tc,shf_CI95_tc,start_times,tWindow=0.1,max_fraction=1,plot=True,pdfdoc=None,low_bound=2.5,high_bound=3.5,plot_errobars=False, plot_individual_lines=True):

    ##===== Increase resolution via interpolation =====##
    stop_times = start_times + tWindow #tWindow is smoothinging the curve
    tStart = start_times[0]; tStop = start_times[-1]
    start_times_1ms = np.arange(tStart,tStop+0.001,0.001)
    stop_times_1ms = start_times_1ms + tWindow

    #Decoding performance
    fn = interpolate.interp1d(stop_times,dc_hits_tc,axis=0,bounds_error=False,fill_value='extrapolate')
    dc_hits_tc_1ms = fn(stop_times_1ms)
    
    #Shuffle Performance 
    fn = interpolate.interp1d(stop_times,shf_hits_tc,axis=0,bounds_error=False,fill_value='extrapolate')
    shf_hits_tc_1ms = fn(stop_times_1ms)
    
    #95% CI Bounds
    fn = interpolate.interp1d(stop_times,shf_CI95_tc,axis=0,bounds_error=False,fill_value='extrapolate')
    shf_CI95_tc_1ms = fn(stop_times_1ms)
    shf_upperbounds_1ms = shf_CI95_tc_1ms[:,:,1]
    
    ##===== Smooth data =====##
    window_len = 21    
    dc_hits_tc_1ms_orig = dc_hits_tc_1ms.copy()
    for iR,runstr in enumerate(['Rest_Dis','Rest_Inh','Run_Dis','Run_Inh']):
        shf_upperbounds_1ms[:,iR] = savgol_filter(shf_CI95_tc_1ms[:,iR,1], window_len, 2)
        for iStim in range(dc_hits_tc.shape[-1]):
            dc_hits_tc_1ms[:,iR,iStim] = savgol_filter(dc_hits_tc_1ms[:,iR,iStim], window_len, 2)
            
    #Take mean over orientations to get overall decoding performance
    
    #EXTRA STUFF TO REMOVE WORST CLASSES
    # Create a mask for the last axis using the specified condition
    # if masking_bad_ones == True:
    #     # Replace the elements to skip with NaN using a loop
    #     print("Assembly that performed poorly: ")
    #     for i in range(dc_hits_tc_1ms.shape[-1]):
    #         if dc_hits_tc_1ms[-100, 0, i] < percentage_masked or dc_hits_tc_1ms[-100, 1, i] < percentage_masked:
    #             dc_hits_tc_1ms[:, :, i] = np.nan
    #             print(i)
    #     decoding_performance_1ms = np.nanmean(dc_hits_tc_1ms, axis=-1)

    #     nan_mask = np.isnan(dc_hits_tc_1ms[-100,0,:])

    #     # Count the number of NaN values
    #     num_nans = np.sum(nan_mask)

    #     # Print the result
    #     print(f"Number of NaN values out of {dc_hits_tc_1ms.shape[-1]}: {num_nans}")
    # else:
    decoding_performance_1ms = np.mean(dc_hits_tc_1ms,axis=-1)
    
    
    #Plot decoding timecourse
    if plot:
        fig, axes = plot_decoding_session_fab_multiple_only(dc_hits_tc_1ms,shf_hits_tc_1ms,shf_CI95_tc_1ms,stop_times_1ms,low_bound,high_bound,plot_errobars,plot_individual_lines)
    
    #===== Calculate and plot speed =====##
    iB2 = None
    fit_handles = []; decoding_speeds = []; decoding_peaks = []
    #Calculate and plot speed
    for iR,runstr in enumerate(['Rest_Dis','Rest_Inh','Run_Dis','Run_Inh']):
        decoding_peaks.append(np.max(decoding_performance_1ms[:,iR]))
        
        #Calculate decoding speed for each 
        params_line, window, R2 = calculate_decoding_speed(decoding_performance_1ms[:,iR],shf_upperbounds_1ms[:,iR],stop_times_1ms,max_fraction,low_bound,high_bound)
        
        #Plot
#         if all(params_line):
#             decoding_speeds.append(params_line[0])
#             if plot:
#                 tmp_handle = plot_speed_multiple(axes[1], stop_times_1ms, params_line, window, R2, runstr)
#                 fit_handles.append(tmp_handle)
#         elif not all(params_line):
#             decoding_speeds.append(np.nan)
            
    ##===== Calculate and plot latency =====##
    #Get the smaller of the transient decoding peaks
    transient_window = np.where((stop_times_1ms > low_bound) & (stop_times_1ms < high_bound))[0]
    mMax_dc_cond  = np.min([np.max(decoding_performance_1ms[transient_window,0]),np.max(decoding_performance_1ms[transient_window,1])])
    
    xy_list = []
    decoding_latencies = np.zeros(4)
    firstbin_latencies = np.zeros(4)
    for iR,runstr in enumerate(['Rest_Dis','Rest_Inh','Run_Dis','Run_Inh']):
        #Calculate latency
        decIntervals, xy_coords, firstbin_latencies[iR] = calculate_decoding_latency(decoding_performance_1ms[:,iR],shf_upperbounds_1ms[:,iR],stop_times_1ms,mMax_dc_cond,max_fraction,'both',low_bound,high_bound)
        
        #Second method for calculating latency
        decoding_latencies[iR] = np.mean(decIntervals)*1E3
        xy_list.append(xy_coords)


    #Calculate delta-latency for plotting
    deltalatencies = np.zeros(2)
    #Calculate the simple measure of delta-latency
    deltalatencies[0] = firstbin_latencies[1] - firstbin_latencies[0]
    #Calculate the 2nd order measure of delta-latency
    deltalatencies[1] = decoding_latencies[1] - decoding_latencies[0]
    plot_shaded_region = True
    
#     #Plot
#     if plot:
#         tmp_handle = plot_latency_multiple(axes[1], xy_list,deltalatencies,firstbin_latencies, max_fraction*mMax_dc_cond,plot_shaded_region)
#         fit_handles.append(tmp_handle)
#         axes[1].legend(handles=fit_handles,loc=1,framealpha=1,shadow=True);

    if pdfdoc is not None:
        pdfdoc.savefig(fig)
#         plt.close(fig)

    decoding_measures = []
#     for iR,runstr in enumerate(['Rest_Dis','Rest_Inh','Run_Dis','Run_Inh']):
#         decoding_measures.append([areaname,runstr,decoding_speeds[iR],firstbin_latencies[iR],decoding_latencies[iR],decoding_peaks[iR]])
    delta_decoding_measures = [*deltalatencies,decoding_peaks[1]-decoding_peaks[0]]
    
    return decoding_measures, delta_decoding_measures, fig
    

def calculate_decoding_speed(decoding_performance_1ms,shf_upperbound_1ms,stop_times_1ms,max_fraction=1.0,low_bound=2.5,high_bound=3.5):

    ##===== Calculate the encoding speed =====##
    #Define interval with transient
    transient_window = np.where((stop_times_1ms > low_bound) & (stop_times_1ms < high_bound))[0]
    bin_at_transientMax = transient_window[np.argmax(decoding_performance_1ms[transient_window])]
    max_dc_cond = np.max(decoding_performance_1ms[transient_window])
    bin_at_XpercentMax = np.where(decoding_performance_1ms > max_fraction*max_dc_cond)[0][0]
    #Find bins that are above chance
    bins_above_chance = decoding_performance_1ms > (shf_upperbound_1ms)

    indy = np.array([]); R2_list = []; param_list = []; indy_list = []
       
    #Make sure it's the transient is actually going up
    for iB,bBool in enumerate(bins_above_chance):
        if iB > bin_at_transientMax: break
#         if (all(bins_above_chance[iB:(iB+25)])) & (stop_times_1ms[iB] > 0): # & (np.sum(bins_above_chance[iB:(iB+50)])/50 > 0.75) & (~bins_above_chance[iB-1]):
        if (all(bins_above_chance[iB:(iB+75)]))  & (~bins_above_chance[iB-1]) & (bins_above_chance[iB]): # & (stop_times_1ms[iB] > 0.025): 
            indy = np.arange(iB-1,bin_at_XpercentMax+1)
                
            indy = [x for x in indy if x >= (low_bound+1)*1000] #1000ms = 1s
            indy = [x for x in indy if x <= high_bound*1000]
#             print(indy)
            
            if (max_fraction*max_dc_cond < 0.4) or (len(indy) < 5): #(len(indy) < 25) & 
                indy = np.arange(iB-1,bin_at_transientMax+1)

#             print(stop_times_1ms[indy])
            slope, intercept, r_value, _, _ = st.linregress(stop_times_1ms[indy],decoding_performance_1ms[indy])

            params_line = [slope, intercept]; R2 = r_value**2
            return params_line, indy, R2
                
    if len(indy) == 0:
        params_line = np.zeros((2,1)) #params_line[:] = np.nan
        window = np.zeros((2,1901))
        R2 = 0
        return params_line, window, R2


def plot_decoding_session_fab_multiple_only(dc_hits_tc,shf_hits_tc,shf_CI95_tc,stop_times,low_bound,high_bound,plot_errobars=False,plot_individual_lines=True):
    
    # Take mean over orientations to get overall decoding performance
    dc_hits_tc_mean = np.nanmean(dc_hits_tc,axis=-1) 
    shf_hits_tc_mean = np.nanmean(shf_hits_tc,axis=-1) 
    shf_CI95_tc_mean = np.nanmean(shf_CI95_tc,axis=1)
    
    dc_hits_tc_std = np.nanstd(dc_hits_tc,axis=-1)
    shf_hits_tc_std = np.nanstd(shf_hits_tc,axis=-1) 

    # Plot decoding results
    fig, ax = plt.subplots(figsize=(12,8))
    ax.set_title('Differential decoding performance per classes')
    ax.set_xlabel('Time [s]')
    ax.set_ylabel('Decoding Performance')
    
    # Legend strings
#     mean_strs = [r'$<\vec \mu^{rest}_{i}>_{orientation}$',r'$<\vec \mu^{run}_{i}>_{orientation}$',r'$<\vec \mu^{run}_{i}>_{orientation}$',r'$<\vec \mu^{run}_{i}>_{orientation}$']
    mean_strs = ['DisNet OFF', 'InhNet OFF','DisNet ON','InhNet ON']
    sess_strs = [r'$\vec \mu^{rest}_{i}$',r'$\vec \mu^{run}_{i}$',r'$\vec \mu^{run}_{i}$',r'$\vec \mu^{run}_{i}$']
    nDCcurves = dc_hits_tc.shape[-1]

    fit_handles = []
    for iR,runstr in enumerate(['Rest_Dis','Rest_Inh','Run_Dis','Run_Inh']):
        # Plot traces
    # Plot traces
        ax.plot(stop_times[:], dc_hits_tc_mean[:,iR], ls='-', lw=2, label=runstr, color=cc_multiple[iR])
        if plot_errobars == True:
            ax.fill_between(stop_times, dc_hits_tc_mean[:,iR]-dc_hits_tc_std[:,iR], dc_hits_tc_mean[:,iR]+dc_hits_tc_std[:,iR], alpha=0.2, color=cc_multiple[iR])
        ax.plot(stop_times[:], shf_hits_tc_mean[:,iR], ls='--', lw=2, label='Shuffled {}'.format(runstr), color=cc_multiple[8])
        if plot_errobars == True:
            ax.fill_between(stop_times, shf_hits_tc_mean[:,iR]-shf_hits_tc_std[:,iR], shf_hits_tc_mean[:,iR]+shf_hits_tc_std[:,iR], alpha=0.2, color=cc_multiple[iR])

        # Create legend handles
        tmp_handle = mlines.Line2D([], [], color=cc_multiple[iR], lw=3, ls='-', label='{}'.format(mean_strs[iR]))
        fit_handles.append(tmp_handle)
        # Plot individual orientations/sessions
        if nDCcurves > 1 and plot_individual_lines == True:
            for iStim in range(nDCcurves): 
                ax.plot(stop_times,dc_hits_tc[:,iR,iStim], color=cc_multiple[iR], alpha=0.1, lw=1.5, ls='-')
            tmp_handle = mlines.Line2D([], [], color=cc_multiple[iR], lw=1.5, alpha=0.60, ls='-', label='    {}'.format(sess_strs[iR]))
            fit_handles.append(tmp_handle)
        # Show the mean 95 confidence interval over behavioral conditions
        shf_color = -1 if (iR == 0 or iR == 1) else 8
        ax.fill_between(stop_times, y1=shf_CI95_tc[:,iR,0], y2=shf_CI95_tc[:,iR,1], alpha=0.25, color=cc_multiple[shf_color])

    # Common plot parameters
    ax.autoscale(tight=True)
    ax.set_ylim([0.0,1])
    ax.set_xlim(right=3)
    ax.axvline([0.0], linestyle='--', color='black', alpha=0.5)
    ax.axhline([0.8], linestyle='--', color='black', alpha=0.5)
    # Move legend to the best position
    ax.legend(handles=fit_handles, loc='upper left', framealpha=1, shadow=True)

    return fig, ax