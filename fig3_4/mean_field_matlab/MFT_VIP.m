% Master script for MFT with Inh cell types
clear all

%---------------------------------------------
% options for running script
% first time: run RUNMFT=1, RUN=1, PLOTMFT=1.
%---------------------------------------------
RUNMFT=1; % Run MFT with scan on J+, find all fixed points, check stability.
RUN=1; % Run effective MFT to calculate potential wells
PLOTMFT=1; % Plot MFT bifurcation havdiagrams, potential wells, gain modulation

cue=struct('cue_option',[],'cue_stat',[],'cue_value',[]);
%-----------------------
% choose network
%-----------------------
% Opt = 'DisNet';
% Opt = 'InhNet';
Opt = 'DisNet_v2';
% Opt = 'InhNet_v2';
%------------------------------------------
% choose parameters for J+ scan and potential wells calculation
%------------------------------------------
cue.cue_option={['VIP']}; % populations affected by the cue, among: 'Pyr','SST','PV','VIP'
cue.cue_stat={'mean'}; % for each population above, choose type of cue: 
% 'gaussian'=increase quenched variance of afferent currents as in Mazzucato et al., 2019
% 'mean'=change mean afferent current

if any(strcmp(Opt,{'DisNet','DisNet_v2'}))
    Jzero=2.6; Jstop=3.2; % values of J+ where MFT fixed point scan starts and stops
    Jplus=3.1; JplusLow=2.7; % large (beyond bifurcation) and small (before bifurcation) values of J+ for calculating linear response etc
    cueset={[0,0.05,0.1,0.15,0.2]}; % for each cue_option, write the set of values in each MFT RUN
    %make J_plus a bit smaller to tune barrier weight
elseif strcmp(Opt,'InhNet')
    Jzero=2.8; Jstop=3.3; % values of J+ where MFT fixed point scan starts and stops
    Jplus=3.1; JplusLow=2.9; % large (beyond bifurcation) and small (before bifurcation) values of J+ for calculating linear response etc
    cueset={[0,0.1,0.2,0.3,0.4]}; % for each cue_option, write the set of values in each MFT RUN
elseif strcmp(Opt,'InhNet_v2')
    Jzero=2.6; Jstop=3.3; % values of J+ where MFT fixed point scan starts and stops (from 2.8 the SST 'sel' start fails to converge)
    Jplus=3.1; JplusLow=2.8; % large (beyond bifurcation) and small (before bifurcation) values of J+ for calculating linear response etc
    if strcmp(cue.cue_option{1},'SST')
        cueset={[0,0.1,0.2,0.3,0.4]}; % SST cue >= 0.45: the 'all' scan picks up the all-zero fixed point; 0.8: stable quiescent symmetric state
    else
        cueset={[0,0.2,0.4,0.6,0.8]}; % wider range: weaker per-cue shift, needed to avoid a stable symmetric state
    end
end
%---------------------
% CUE OPTIONS
%---------------------
cue_mode=1; % 0,1 for no cue or yes cue, runs MFT with the same network, but different external
% perturbations referred to as 'cue
% below, only active if cue_mode=1
stimset=[0]; % sensory stimulus, currently disabled
nbins_grid=[50 50]; % for the effective MFT calculation, # of bins in firing rate space to make a square grid for clusters 1 and 2 [NOTE: large values increase computation time quadratically!!]

% pack options into a structure:
extra=cell(1,numel(cueset{1}));% extra=''; % 
if cue_mode
    for i_c=1:numel(cueset{1})
        for i=1:numel(cue.cue_option)
            extra{i_c}=[extra{i_c} '_' cue.cue_option{i} '[' cue.cue_stat{i}(1) '' num2str(cueset{i}(i_c)) ']'];
        end
    end
end
tmpv=struct('Jplus',Jplus,'Opt',Opt,'nbins_grid',nbins_grid,'cue_mode',cue_mode,'cueset',{cueset},'cue',{cue},'stimset',stimset,'extra',{extra},'RUN',RUN);

%% run scripts
MFT_run;

