%Script to load, preprocess and plot behavioral data from MEG sample reported in Luettgau et al., 2024

clc; clear all; close all;

format compact

write_data = 1; %write data to long format (for GLMs)?
save_plots = 1; %save plots to folder?

%path to functions/data
addpath(['.', filesep, 'functions'])
data_dir = ['.', filesep, 'data'];
data_all_dir = ['.', filesep, 'data', filesep, 'all_data'];

save_dir = data_dir;
plotpath = ['.', filesep, 'plots'];

% Final sample 
excluded = [503 510 523 524 528 527 553 558];%which subjects to exclude (low motivation, falling a asleep during task or terminated scan)

%load age and show demographics
age = readmatrix([data_dir, filesep, 'age.xlsx']);
median(age(~ismember(age(:,1), excluded),2))
std(age(~ismember(age(:,1), excluded),2))
min(age(~ismember(age(:,1), excluded),2))
max(age(~ismember(age(:,1), excluded),2))

cd(data_dir)
all_task_data = dir('markov_LOG*.mat');

cd all_data/
all_task_data_WS = dir('markov_LOG*.mat');

%initialize variables
exp_long_data_file_final = [];
inf_long_data_file_final = [];
exp_trans_long_data_file_final = [];
inf_trans_long_data_file_final = [];
exp_aggregated_data_file_final = [];
exp_trans_aggregated_data_file_final = [];
inf_aggregated_data_file_final = [];
inf_trans_aggregated_data_file_final = [];
joint_trans_aggregate_data_file_final = [];
joint_prior_aggregate_data_file_final = [];


trial_num_prior = 54;
trial_num_transfer = 48;

%aggregate data
results = NaN(size(all_task_data,1),62);

%trial by trial data
corr_resp_all = NaN(size(all_task_data,1),trial_num_prior);
corr_resp_prim = NaN(size(all_task_data,1),trial_num_prior/2);
corr_resp_sec = NaN(size(all_task_data,1),trial_num_prior/2);
corr_resp_all_no_nan = NaN(size(all_task_data,1),trial_num_prior);

inf_corr_resp_all = NaN(size(all_task_data,1),trial_num_prior);
inf_corr_resp_prim = NaN(size(all_task_data,1),trial_num_prior/2);
inf_corr_resp_sec = NaN(size(all_task_data,1),trial_num_prior/2);
inf_corr_resp_all_no_nan = NaN(size(all_task_data,1),trial_num_prior);
inf_all_corr_resp_prim = NaN(size(all_task_data,1),trial_num_prior);
inf_all_corr_resp_sec = NaN(size(all_task_data,1),trial_num_prior);

trans_corr_resp_all = NaN(size(all_task_data,1),trial_num_transfer);
trans_corr_resp_prim = NaN(size(all_task_data,1),trial_num_transfer/2);
trans_corr_resp_sec = NaN(size(all_task_data,1),trial_num_transfer/2);
trans_corr_resp_all_no_nan = NaN(size(all_task_data,1),trial_num_transfer);

trans_inf_corr_resp_all = NaN(size(all_task_data,1),trial_num_transfer);
trans_inf_corr_resp_prim = NaN(size(all_task_data,1),trial_num_transfer/2);
trans_inf_corr_resp_sec = NaN(size(all_task_data,1),trial_num_transfer/2);
trans_inf_corr_resp_all_no_nan = NaN(size(all_task_data,1),trial_num_transfer);

trans_inf_all_corr_resp_prim = NaN(size(all_task_data,1),trial_num_transfer/2);
trans_inf_all_corr_resp_sec = NaN(size(all_task_data,1),trial_num_transfer/2);
 


%% 
for i = 1:length(all_task_data)
    
    cd ..

    experimental_data = [];
    exp_long_data_file = [];
    inf_long_data_file = [];
    sched_presented = [];
    markov = [];
    markov_all = [];

    %read experimental data file to table
    markov = load(all_task_data(i).name);
    markov = markov.markov;
    experimental_data = markov.results;
    subID = markov.infoP;
    
    cd all_data/
    markov_all = load(all_task_data_WS(i).name);

    sched_raw = markov_all.sched_raw;

    %subID to results files
    results(i,1) = subID;
     
    corr_resp_all(i,1) = subID;
    corr_resp_prim(i,1) = subID;
    corr_resp_sec(i,1) = subID;
    corr_resp_all_no_nan(i,1) = subID;
    
    inf_corr_resp_all(i,1) = subID;
    inf_corr_resp_prim(i,1) = subID;
    inf_corr_resp_sec(i,1) = subID;
    inf_corr_resp_all_no_nan(i,1) = subID;

    trans_corr_resp_all(i,1) = subID;
    trans_corr_resp_prim(i,1) = subID;
    trans_corr_resp_sec(i,1) = subID;
    trans_corr_resp_all_no_nan(i,1) = subID;
    
    trans_inf_corr_resp_all(i,1) = subID;
    trans_inf_corr_resp_prim(i,1) = subID;
    trans_inf_corr_resp_sec(i,1) = subID;
    trans_inf_corr_resp_all_no_nan(i,1) = subID;

    inf_trial_types_prim_corr(i,1) = subID;
    inf_trial_types_sec_corr(i,1) = subID;


    %delete all idx
    exp_trial_idx = [];
    exp_primary_probes_trial_idx = [];
    exp_secondary_probes_trial_idx = [];
    exp_previous_probes_trial_idx = [];
    exp_combined_trial_idx = [];

    
    inf_trial_idx = [];
    inf_primary_probe_trial_idx = [];
    inf_primary_probe_trial_idx_corrected = [];
    inf_secondary_probe_trial_idx = [];
    inf_secondary_probe_trial_idx_corrected = [];
    inf_primary_probe_trial_idx_nan = [];
    inf_secondary_probe_trial_idx_nan = [];

    inf_combined_trial_idx = [];
    
    if sum(results(i,1) == excluded) == 0

        %condition
        results(i,8) = markov_all.condition;

        %condition recoded
        if results(i,8) == 1
            results(i,9) = -0.5;
        else
            results(i,9) = 0.5;
        end

    %% experience probes
    %find experience probe trials
    exp_trial_idx = 1:trial_num_prior;
    
    if numel(exp_trial_idx) ~= trial_num_prior
       disp(['number of seq learning trials: ' num2str(numel(exp_trial_idx))])
    end
    
    %find time out trials seq learning
    exp_timeout_idx = find(isnan(experimental_data(exp_trial_idx,28)));

    %corrected number of trials with a response
    exp_trial_idx_corrected = exp_trial_idx;
    exp_trial_idx_nan = zeros(size(exp_trial_idx,1),1);

    for j = 1:size(exp_timeout_idx,1)
        exp_trial_idx_corrected(exp_trial_idx_corrected == exp_timeout_idx(j)) = [];
        exp_trial_idx_nan(exp_trial_idx == exp_timeout_idx(j)) = 1;
    end
        
        
    %percent correct during experience probes - excluding missing response trials 
    results(i,2) = nansum(experimental_data(exp_trial_idx_corrected,30));
    results(i,3) = nansum(experimental_data(exp_trial_idx_corrected,30)) / numel(exp_trial_idx_corrected);

    %find different probe trial types during experience probes
    %primary probe trials
    exp_primary_probes_trial_idx = find(experimental_data(exp_trial_idx,27) == 1);
    exp_primary_probes_trial_idx_corrected = exp_primary_probes_trial_idx;
    %secondary probe trials
    exp_secondary_probes_trial_idx = find(experimental_data(exp_trial_idx,27) == 2);
    exp_secondary_probes_trial_idx_corrected = exp_secondary_probes_trial_idx;
    
    %number of trials with a response (corrected trials)
    exp_primary_probes_trial_idx_nan = zeros(size(exp_primary_probes_trial_idx,1),1);
    exp_secondary_probes_trial_idx_nan = zeros(size(exp_secondary_probes_trial_idx,1),1);

    for j = 1:size(exp_timeout_idx,1)
        exp_primary_probes_trial_idx_corrected(exp_primary_probes_trial_idx_corrected == exp_timeout_idx(j)) = [];
        exp_primary_probes_trial_idx_nan(exp_primary_probes_trial_idx == exp_timeout_idx(j)) = 1;

        exp_secondary_probes_trial_idx_corrected(exp_secondary_probes_trial_idx_corrected == exp_timeout_idx(j)) = [];
        exp_secondary_probes_trial_idx_nan(exp_secondary_probes_trial_idx == exp_timeout_idx(j)) = 1;
    end
    
    
    %percent correct of different probe trial types during experience
    %learning - excluding missing response trials 
    %primary
    results(i,4) = nansum(experimental_data(exp_primary_probes_trial_idx_corrected,30));
    results(i,5) = nansum(experimental_data(exp_primary_probes_trial_idx_corrected,30)) / numel(exp_primary_probes_trial_idx_corrected);
    
    %secondary
    results(i,6) = nansum(experimental_data(exp_secondary_probes_trial_idx_corrected,30));
    results(i,7) = nansum(experimental_data(exp_secondary_probes_trial_idx_corrected,30)) / numel(exp_secondary_probes_trial_idx_corrected);
    
    %write percent correct trajectories, overall and different trial types
    %- replace missing response trials with NaN
    %overall
    corr_resp_all_reduced = experimental_data(exp_trial_idx,30)';
    corr_resp_all_no_nan(i,2:numel(exp_trial_idx)+1) = corr_resp_all_reduced;
    corr_resp_all_reduced(exp_trial_idx_nan==1) = NaN;

    corr_resp_all(i,2:numel(exp_trial_idx)+1) = corr_resp_all_reduced;

    %primary
    corr_resp_prim_reduced = experimental_data(exp_primary_probes_trial_idx,30)';
    corr_resp_prim_reduced(exp_primary_probes_trial_idx_nan==1) = NaN;

    corr_resp_prim(i,2:numel(exp_primary_probes_trial_idx)+1) = corr_resp_prim_reduced;
    
    %secondary
    corr_resp_sec_reduced = experimental_data(exp_secondary_probes_trial_idx,30)';
    corr_resp_sec_reduced(exp_secondary_probes_trial_idx_nan==1) = NaN;
    
    corr_resp_sec(i,2:numel(exp_secondary_probes_trial_idx)+1) = corr_resp_sec_reduced;


    %% experience probes
   
    %split different probe trials by phases - replace missing response trials with NaN
    exp_combined_trial_idx = [exp_trial_idx' experimental_data(exp_trial_idx,27)];
    exp_combined_trial_idx(exp_trial_idx_nan==1,2) = NaN;
   
    
    %% write long data - experience probes
    all_exp_prior_corr = [];
    all_exp_prior_corr = experimental_data(exp_trial_idx,30);
    
    %trial type indices
    exp_prior_trial_type_idx = [];
    exp_prior_trial_type_idx = experimental_data(exp_trial_idx,27);
    
    for k = 1:size(exp_prior_trial_type_idx,1)
        if exp_prior_trial_type_idx(k,1) == 1
            exp_prior_trial_type_idx_rec(k,1) = -1;
        else
            exp_prior_trial_type_idx_rec(k,1) = 1;
        end
    end   
        
        
    subidx = results(i,1);
    subj = i;
    
    %aggregated data
    exp_aggregated_data_file(1:2,1) = subidx; %subID
    exp_aggregated_data_file(1:2,2) = subj; %subject number
    exp_aggregated_data_file(1,3) = results(i,4); %primary correct
    exp_aggregated_data_file(1,4) = numel(exp_primary_probes_trial_idx_corrected); %number of primary trials
    exp_aggregated_data_file(2,3) = results(i,6); %secondary correct
    exp_aggregated_data_file(2,4) = numel(exp_secondary_probes_trial_idx_corrected); %number of secondary trials
    exp_aggregated_data_file(1:2,5) = [-0.5 0.5];%trial types
    exp_aggregated_data_file(1:2,6) = results(i,9);
    exp_aggregated_data_file(1:2,7) = [1 2];%trial types
    exp_aggregated_data_file(1:2,8) = results(i,8);
    
    %concatenate
    exp_aggregated_data_file_final = [exp_aggregated_data_file_final; exp_aggregated_data_file];
    
    subidx = repmat(results(i,1),trial_num_prior,1);

    %long data file
    exp_long_data_file(1:trial_num_prior,1) = subidx; %subID
    exp_long_data_file(1:trial_num_prior,2) = subj; %subject number
    exp_long_data_file(1:trial_num_prior,3) = all_exp_prior_corr; %correct/incorrect response
    exp_long_data_file(1:trial_num_prior,4) = exp_prior_trial_type_idx_rec; %trial type
    exp_long_data_file(:,5) = 1:size(exp_long_data_file,1); %trial number
    exp_long_data_file(:,6) = results(i,9);  %condition

    %concatenate
    exp_long_data_file_final = [exp_long_data_file_final; exp_long_data_file];
    
    

    %% experience probes - transfer phase
    
    %find experience probe trials in transfer           
    trans_exp_trial_idx = trial_num_prior+1:trial_num_prior+trial_num_transfer;

    if numel(trans_exp_trial_idx) ~= trial_num_transfer
       disp(['number of transfer seq learning trials: ' num2str(numel(trans_exp_trial_idx))])
    end
    
    %find time out trials seq learning
    trans_exp_timeout_idx = find(isnan(experimental_data(trans_exp_trial_idx,28)));

    %corrected number of trials with a response
    trans_exp_trial_idx_corrected = trans_exp_trial_idx;
    trans_exp_trial_idx_nan = zeros(size(trans_exp_trial_idx,1),1);

    for j = 1:size(trans_exp_timeout_idx,1)
        trans_exp_trial_idx_corrected(trans_exp_trial_idx_corrected == trans_exp_timeout_idx(j) + trial_num_prior) = [];
        trans_exp_trial_idx_nan(trans_exp_trial_idx == trans_exp_timeout_idx(j)) = 1;
    end
    
    trans_bla = [trans_exp_trial_idx trans_exp_trial_idx_nan];
    
    %percent correct during experience probes - excluding missing response trials 
    results(i,43) = nansum(experimental_data(trans_exp_trial_idx_corrected,30));
    results(i,44) = nansum(experimental_data(trans_exp_trial_idx_corrected,30)) / numel(trans_exp_trial_idx_corrected);
    
    
    %find different probe trial types during experience probes
    %primary probe trials
    trans_exp_primary_probes_trial_idx = find(experimental_data(trans_exp_trial_idx,27) == 1) + trial_num_prior;
    trans_exp_primary_probes_trial_idx_corrected = trans_exp_primary_probes_trial_idx;
    %secondary probe trials
    trans_exp_secondary_probes_trial_idx = find(experimental_data(trans_exp_trial_idx,27) == 2) + trial_num_prior;
    trans_exp_secondary_probes_trial_idx_corrected = trans_exp_secondary_probes_trial_idx;
    
    %number of trials with a response (corrected trials)
    trans_exp_primary_probes_trial_idx_nan = zeros(size(trans_exp_primary_probes_trial_idx,1),1);
    trans_exp_secondary_probes_trial_idx_nan = zeros(size(trans_exp_secondary_probes_trial_idx,1),1);

    for j = 1:size(trans_exp_timeout_idx,1)
        trans_exp_primary_probes_trial_idx_corrected(trans_exp_primary_probes_trial_idx_corrected == trans_exp_timeout_idx(j) + trial_num_prior) = [];
        trans_exp_primary_probes_trial_idx_nan(trans_exp_primary_probes_trial_idx == trans_exp_timeout_idx(j)) = 1;

        trans_exp_secondary_probes_trial_idx_corrected(trans_exp_secondary_probes_trial_idx_corrected == trans_exp_timeout_idx(j) + trial_num_prior) = [];
        trans_exp_secondary_probes_trial_idx_nan(trans_exp_secondary_probes_trial_idx == trans_exp_timeout_idx(j)) = 1;

    end
    
    
    %percent correct of different probe trial types during experience probes
    %learning - excluding missing response trials 
    %primary
    results(i,45) = nansum(experimental_data(trans_exp_primary_probes_trial_idx_corrected,30));
    results(i,46) = nansum(experimental_data(trans_exp_primary_probes_trial_idx_corrected,30)) / numel(trans_exp_primary_probes_trial_idx_corrected);
    
    %secondary
    results(i,47) = nansum(experimental_data(trans_exp_secondary_probes_trial_idx_corrected,30));
    results(i,48) = nansum(experimental_data(trans_exp_secondary_probes_trial_idx_corrected,30)) / numel(trans_exp_secondary_probes_trial_idx_corrected);
    
    %write percent correct trajectories, overall and different trial types
    %- replace missing response trials with NaN
    %overall
    trans_corr_resp_all_reduced = experimental_data(trans_exp_trial_idx,30)';
    trans_corr_resp_all_no_nan(i,2:numel(trans_exp_trial_idx)+1) = trans_corr_resp_all_reduced;
    trans_corr_resp_all_reduced(trans_exp_trial_idx_nan==1) = NaN;

    trans_corr_resp_all(i,2:numel(trans_exp_trial_idx)+1) = trans_corr_resp_all_reduced;

    %primary
    trans_corr_resp_prim_reduced = experimental_data(trans_exp_primary_probes_trial_idx,30)';
    trans_corr_resp_prim_reduced(trans_exp_primary_probes_trial_idx==1) = NaN;

    trans_corr_resp_prim(i,2:numel(trans_exp_primary_probes_trial_idx)+1) = trans_corr_resp_prim_reduced;
    
    %secondary
    trans_corr_resp_sec_reduced = experimental_data(trans_exp_secondary_probes_trial_idx,30)';
    trans_corr_resp_sec_reduced(trans_exp_secondary_probes_trial_idx_nan==1) = NaN;
    
    trans_corr_resp_sec(i,2:numel(trans_exp_secondary_probes_trial_idx)+1) = trans_corr_resp_sec_reduced;
    

    %% write long data - experience probes
    %should this be changed to exclude trials with missing responses?
    all_exp_trans_corr = [];
    all_exp_trans_corr = experimental_data(trans_exp_trial_idx,30);
    
    subidx = results(i,1);
    subj = i;
    
    seq_trans_trial_num_all = 1:numel(trans_exp_trial_idx);
    
    %trial type indices
    exp_trans_trial_type_idx = [];
    
    exp_trans_trial_type_idx = experimental_data(trans_exp_trial_idx,27);
         
    for k = 1:size(exp_trans_trial_type_idx,1)
        if exp_trans_trial_type_idx(k,1) == 1
            exp_trans_trial_type_idx_rec(k,1) = -1;
        else
            exp_trans_trial_type_idx_rec(k,1) = 1;
        end
    end   
        

    %aggregated data
    exp_trans_aggregated_data_file(1:2,1) = subID; %subID
    exp_trans_aggregated_data_file(1:2,2) = subj; %subject number
    exp_trans_aggregated_data_file(1,3) = results(i,45); %primary correct
    exp_trans_aggregated_data_file(1,4) = numel(trans_exp_primary_probes_trial_idx_corrected); %number of primary trials
    exp_trans_aggregated_data_file(2,3) = results(i,47); %secondary correct
    exp_trans_aggregated_data_file(2,4) = numel(trans_exp_secondary_probes_trial_idx_corrected); %number of secondary trials
    exp_trans_aggregated_data_file(1:2,5) = [-0.5 0.5];%trial types
    exp_trans_aggregated_data_file(1:2,6) = results(i,9);
    exp_trans_aggregated_data_file(1:2,7) = [1 2];%trial types
    exp_trans_aggregated_data_file(1:2,8) = results(i,8);
    
    %concatenate
    exp_trans_aggregated_data_file_final = [exp_trans_aggregated_data_file_final; exp_trans_aggregated_data_file];
    
    
    subidx = [];
    subidx = repmat(results(i,1),trial_num_transfer,1);
    
    %write to long data format
    exp_trans_long_data_file(1:size(all_exp_trans_corr,1),1) = subidx; %subID
    exp_trans_long_data_file(1:size(all_exp_trans_corr,1),2) = subj; %subject number
    exp_trans_long_data_file(:,3) = all_exp_trans_corr; %correct/incorrect response
    exp_trans_long_data_file(:,4) = exp_trans_trial_type_idx_rec; %trial type
    exp_trans_long_data_file(:,5) = seq_trans_trial_num_all';  %trial number 
    exp_trans_long_data_file(:,6) = results(i,9);  %condition


    %concatenate
    exp_trans_long_data_file_final = [exp_trans_long_data_file_final; exp_trans_long_data_file];
    
       
    %% inference probes
    
    %find inference phase trials              
    inf_trial_idx = 1:trial_num_prior;        
    
    if numel(inf_trial_idx) ~= trial_num_prior
       disp(['number of inf probe trials: ' num2str(numel(inf_trial_idx))])
    end
    
    %find time out inf probe trials 
    inf_timeout_idx = find(isnan(experimental_data(inf_trial_idx,37)));

    %corrected number of trials with a response
    inf_trial_idx_corrected = inf_trial_idx;
    inf_trial_idx_nan = zeros(size(inf_trial_idx,1),1);

    for j = 1:size(inf_timeout_idx,1)
        inf_trial_idx_corrected(inf_trial_idx_corrected == inf_timeout_idx(j)) = [];
        inf_trial_idx_nan(inf_trial_idx == inf_timeout_idx(j)) = 1;
    end
                
    %percent correct during inference probes - excluding NaN trials
    results(i,34) = sum(experimental_data(inf_trial_idx_corrected,39));
    results(i,35) = sum(experimental_data(inf_trial_idx_corrected,39)) / numel(inf_trial_idx_corrected);

    %find different inference probe trial types
    %primary probe trials
    inf_primary_probe_trial_idx = find(experimental_data(inf_trial_idx,36) == 1);
    inf_primary_probe_trial_idx_corrected = inf_primary_probe_trial_idx;
    %secondary probe trials
    inf_secondary_probe_trial_idx = find(experimental_data(inf_trial_idx,36) == 2);
    inf_secondary_probe_trial_idx_corrected = inf_secondary_probe_trial_idx;
    
    %number of trials with a response (corrected trials)
    inf_primary_probe_trial_idx_nan = zeros(size(inf_primary_probe_trial_idx,1),1);
    inf_secondary_probe_trial_idx_nan = zeros(size(inf_secondary_probe_trial_idx,1),1);

    for j = 1:size(inf_timeout_idx,1)
        inf_primary_probe_trial_idx_corrected(inf_primary_probe_trial_idx_corrected == inf_timeout_idx(j)) = [];
        inf_primary_probe_trial_idx_nan(inf_primary_probe_trial_idx == inf_timeout_idx(j)) = 1;

        inf_secondary_probe_trial_idx_corrected(inf_secondary_probe_trial_idx_corrected == inf_timeout_idx(j)) = [];
        inf_secondary_probe_trial_idx_nan(inf_secondary_probe_trial_idx == inf_timeout_idx(j)) = 1;
    end
   
    %percent correct primary inference probes 
    results(i,38) = sum(experimental_data(inf_primary_probe_trial_idx_corrected,39));
    results(i,39) = sum(experimental_data(inf_primary_probe_trial_idx_corrected,39)) / numel(inf_primary_probe_trial_idx_corrected);
    
    %percent correct secondary inference probes 
    results(i,40) = sum(experimental_data(inf_secondary_probe_trial_idx_corrected,39));
    results(i,41) = sum(experimental_data(inf_secondary_probe_trial_idx_corrected,39)) / numel(inf_secondary_probe_trial_idx_corrected);

    %write percent correct trajectories, overall and different trial types
    %- replace missing response trials with NaN
    %overall
    inf_corr_resp_all_reduced = experimental_data(inf_trial_idx,39)';
    inf_corr_resp_all_reduced(inf_trial_idx_nan==1) = NaN;
    inf_corr_resp_all_no_nan(i,2:numel(inf_trial_idx)+1) = inf_corr_resp_all_reduced;
    inf_corr_resp_all(i,2:numel(inf_trial_idx)+1) = inf_corr_resp_all_reduced;
    
    %primary
    inf_corr_resp_prim_reduced = experimental_data(inf_primary_probe_trial_idx,39)';
    inf_corr_resp_prim_reduced(inf_primary_probe_trial_idx_nan==1) = NaN;

    inf_corr_resp_prim(i,2:numel(inf_primary_probe_trial_idx)+1) = inf_corr_resp_prim_reduced;
    
    %secondary
    inf_corr_resp_sec_reduced = experimental_data(inf_secondary_probe_trial_idx,39)';
    inf_corr_resp_sec_reduced(inf_secondary_probe_trial_idx_nan==1) = NaN;
    
    inf_corr_resp_sec(i,2:numel(inf_secondary_probe_trial_idx)+1) = inf_corr_resp_sec_reduced;
    

    %% inference probes - different phases
   
    %split different probe trials by phases - replace missing response trials with NaN
    inf_combined_trial_idx = [inf_trial_idx' experimental_data(inf_trial_idx,36)];
    inf_combined_trial_idx(inf_trial_idx_nan==1,2) = NaN;
    inf_phase_idx(inf_trial_idx_nan==1,1) = NaN;
    
    all_inf_features(i,1) = results(i,1);
    all_inf_features(i,2:trial_num_prior+1) = inf_combined_trial_idx(:,2);


    %% write long data - inference probes
    %should this be changed to exclude trials with missing responses?
    all_inf_corr = [];
    all_inf_corr = experimental_data(inf_trial_idx,39);
    
    subidx = results(i,1);
    subj = i;
    
    inf_trial_num_all = 1:size(inf_trial_idx,1);
    
    %trial type indices
    inf_trial_type_idx = [];
    
    inf_trial_type_idx = experimental_data(inf_trial_idx,36);
    
    for k = 1:size(inf_trial_type_idx,1)
        if inf_trial_type_idx(k,1) == 1
            inf_trial_type_idx_rec(k,1) = -1;
        else
            inf_trial_type_idx_rec(k,1) = 1;
        end
    end   
        
        
    subidx = results(i,1);
    subj = i;
    
    %aggregated data
    inf_aggregated_data_file(1:2,1) = subidx; %subID
    inf_aggregated_data_file(1:2,2) = subj; %subject number
    inf_aggregated_data_file(1,3) = results(i,38); %primary correct
    inf_aggregated_data_file(1,4) = numel(inf_primary_probe_trial_idx_corrected); %number of primary trials
    inf_aggregated_data_file(2,3) = results(i,40); %secondary correct
    inf_aggregated_data_file(2,4) = numel(inf_secondary_probe_trial_idx_corrected); %number of secondary trials
    inf_aggregated_data_file(1:2,5) = [-0.5 0.5];%trial types
    inf_aggregated_data_file(1:2,6) = results(i,9);
    inf_aggregated_data_file(1:2,5) = [-0.5 0.5];%trial types
    inf_aggregated_data_file(1:2,7) = [1 2];%trial types
    inf_aggregated_data_file(1:2,8) = results(i,8);
    
    %concatenate
    inf_aggregated_data_file_final = [inf_aggregated_data_file_final; inf_aggregated_data_file];
      
    
    subidx = repmat(results(i,1),trial_num_prior,1);
   
    %find maximum trial number and rescale (for MCMC)
    max_trial_num_inf_all = numel(inf_trial_idx);
     
    %write to long data format
    inf_long_data_file(1:size(all_inf_corr,1),1) = subidx; %subID
    inf_long_data_file(1:size(all_inf_corr,1),2) = subj; %subject number
    inf_long_data_file(:,3) = all_inf_corr; %correct/incorrect response
    inf_long_data_file(:,4) = inf_trial_type_idx; %trial type
    inf_long_data_file(:,5) = inf_trial_num_all';  %trial number 
    inf_long_data_file(:,6) = results(i,9);  %condition

    %concatenate
    inf_long_data_file_final = [inf_long_data_file_final; inf_long_data_file];
  
    % joint seq probes and inf probes
    joint_prior_aggregate_data_file_final = [joint_prior_aggregate_data_file_final; [exp_aggregated_data_file [-0.5; -0.5]] ; [inf_aggregated_data_file [0.5; 0.5]] ];

    %% inference probes in transfer
    %find inference trials              
    trans_inf_trial_idx = trial_num_prior+1:trial_num_prior+trial_num_transfer;
    
    if numel(trans_inf_trial_idx) ~= trial_num_transfer
       disp(['number of inf probe trials in transfer: ' num2str(numel(trans_inf_trial_idx))])
    end                     
    
    %find time out inf probe trials 
    trans_inf_timeout_idx = find(isnan(experimental_data(trans_inf_trial_idx,37)));
    
    %corrected number of trials with a response
    trans_inf_trial_idx_corrected = trans_inf_trial_idx;
    trans_inf_trial_idx_nan = zeros(size(trans_inf_trial_idx,1),1);

    for j = 1:size(trans_inf_timeout_idx,1)
        trans_inf_trial_idx_corrected(trans_inf_trial_idx_corrected == trans_inf_timeout_idx(j) + trial_num_prior) = [];
        trans_inf_trial_idx_nan(trans_inf_trial_idx == trans_inf_timeout_idx(j)) = 1;
    end
    
    %find different inference probe trial types
    %primary probe trials
    trans_inf_primary_probe_trial_idx = find(experimental_data(trans_inf_trial_idx,36) == 1) + trial_num_prior;
    trans_inf_primary_probe_trial_idx_corrected = trans_inf_primary_probe_trial_idx;
    %secondary probe trials
    trans_inf_secondary_probe_trial_idx = find(experimental_data(trans_inf_trial_idx,36) == 2) + trial_num_prior;
    trans_inf_secondary_probe_trial_idx_corrected = trans_inf_secondary_probe_trial_idx;
    
    %number of trials with a response (corrected trials)
    trans_inf_primary_probe_trial_idx_nan = zeros(size(trans_inf_primary_probe_trial_idx,1),1);
    trans_inf_secondary_probe_trial_idx_nan = zeros(size(trans_inf_secondary_probe_trial_idx,1),1);

    for j = 1:size(trans_inf_timeout_idx,1)
        trans_inf_primary_probe_trial_idx_corrected(trans_inf_primary_probe_trial_idx_corrected == trans_inf_timeout_idx(j) + trial_num_prior) = [];
        trans_inf_primary_probe_trial_idx_nan(trans_inf_primary_probe_trial_idx == trans_inf_timeout_idx(j)) = 1;

        trans_inf_secondary_probe_trial_idx_corrected(trans_inf_secondary_probe_trial_idx_corrected == trans_inf_timeout_idx(j) + trial_num_prior) = [];
        trans_inf_secondary_probe_trial_idx_nan(trans_inf_secondary_probe_trial_idx == trans_inf_timeout_idx(j)) = 1;
    end
   
    %percent correct during inference probes - excluding NaN trials
    results(i,49) = sum(experimental_data(trans_inf_trial_idx_corrected,39));
    results(i,50) = sum(experimental_data(trans_inf_trial_idx_corrected,39)) / numel(trans_inf_trial_idx_corrected);
    
    %percent correct primary inference probes 
    results(i,51) = sum(experimental_data(trans_inf_primary_probe_trial_idx_corrected,39));
    results(i,52) = sum(experimental_data(trans_inf_primary_probe_trial_idx_corrected,39)) / numel(trans_inf_primary_probe_trial_idx_corrected);
    
    %percent correct secondary inference probes 
    results(i,53) = sum(experimental_data(trans_inf_secondary_probe_trial_idx_corrected,39));
    results(i,54) = sum(experimental_data(trans_inf_secondary_probe_trial_idx_corrected,39)) / numel(trans_inf_secondary_probe_trial_idx_corrected);
    
    %write percent correct trajectories, overall and different trial types
    %- replace missing response trials with NaN
    %overall
    trans_inf_corr_resp_all_reduced = experimental_data(trans_inf_trial_idx,39)';
    trans_inf_corr_resp_all_reduced(trans_inf_trial_idx_nan==1) = NaN;
    trans_inf_corr_resp_all_no_nan(i,2:numel(trans_inf_trial_idx)+1) = trans_inf_corr_resp_all_reduced;
    trans_inf_corr_resp_all(i,2:numel(trans_inf_trial_idx)+1) = trans_inf_corr_resp_all_reduced;
    
    %primary
    trans_inf_corr_resp_prim_reduced = experimental_data(trans_inf_primary_probe_trial_idx,39)';
    trans_inf_corr_resp_prim_reduced(trans_inf_primary_probe_trial_idx_nan==1) = NaN;

    trans_inf_corr_resp_prim(i,2:numel(trans_inf_primary_probe_trial_idx)+1) = trans_inf_corr_resp_prim_reduced;
    
    %secondary
    trans_inf_corr_resp_sec_reduced = experimental_data(trans_inf_secondary_probe_trial_idx,39)';
    trans_inf_corr_resp_sec_reduced(trans_inf_secondary_probe_trial_idx_nan==1) = NaN;
    
    trans_inf_corr_resp_sec(i,2:numel(trans_inf_secondary_probe_trial_idx)+1) = trans_inf_corr_resp_sec_reduced;
   

    %% write long data - inference probes
    %should this be changed to exclude trials with missing responses?
    all_inf_trans_corr = [];
    all_inf_trans_corr = experimental_data(trans_inf_trial_idx,39);
    
    subidx = results(i,1);
    subj = i;
    
    inf_trans_trial_num_all = 1:numel(trans_inf_trial_idx);
    
    %trial type indices
    inf_trans_trial_type_idx = [];
    
    inf_trans_trial_type_idx = experimental_data(trans_inf_trial_idx,36);
    
         
    for k = 1:size(inf_trans_trial_type_idx,1)
        if inf_trans_trial_type_idx(k,1) == 1
            inf_trans_trial_type_idx_rec(k,1) = -1;
        else
            inf_trans_trial_type_idx_rec(k,1) = 1;
        end
    end   
        
        
    %aggregated data
    inf_trans_aggregated_data_file(1:2,1) = subidx; %subID
    inf_trans_aggregated_data_file(1:2,2) = subj; %subject number
    inf_trans_aggregated_data_file(1,3) = results(i,51); %primary correct
    inf_trans_aggregated_data_file(1,4) = numel(trans_inf_primary_probe_trial_idx_corrected); %number of primary trials
    inf_trans_aggregated_data_file(2,3) = results(i,53); %secondary correct
    inf_trans_aggregated_data_file(2,4) = numel(trans_inf_secondary_probe_trial_idx_corrected); %number of secondary trials
    inf_trans_aggregated_data_file(1:2,5) = [-0.5 0.5];%trial types
    inf_trans_aggregated_data_file(1:2,6) = results(i,9);
    inf_trans_aggregated_data_file(1:2,7) = [1 2];%trial types
    inf_trans_aggregated_data_file(1:2,8) = results(i,8);
    
    
    %concatenate
    inf_trans_aggregated_data_file_final = [inf_trans_aggregated_data_file_final; inf_trans_aggregated_data_file];
    
    
    subidx = [];
    subidx = repmat(results(i,1),trial_num_transfer,1);

    %write to long data format
    inf_trans_long_data_file(1:size(all_inf_trans_corr,1),1) = subidx; %subID
    inf_trans_long_data_file(1:size(all_inf_trans_corr,1),2) = subj; %subject number
    inf_trans_long_data_file(:,3) = all_inf_trans_corr; %correct/incorrect response
    %inf_trans_long_data_file(:,3) = trans_inf_corr_resp_all(i,2:end)';
    inf_trans_long_data_file(:,4) = inf_trans_trial_type_idx_rec; %trial type
    inf_trans_long_data_file(:,5) = inf_trans_trial_num_all';  %trial number 
    inf_trans_long_data_file(:,6) = results(i,9);  %condition    

    %concatenate
    inf_trans_long_data_file_final = [inf_trans_long_data_file_final; inf_trans_long_data_file];
    
    % joined seq probes and inf probes
    joint_trans_aggregate_data_file_final = [joint_trans_aggregate_data_file_final; [exp_trans_aggregated_data_file [-0.5; -0.5]] ; [inf_trans_aggregated_data_file [0.5; 0.5]] ];
    

    %% get different inference probe types during transfer
    all_trans_inf_types_idx = get_inference_probe_types_meg(sched_raw);

    all_inf_trial_idx(:,1) = all_trans_inf_types_idx.novel_novel_idx + trial_num_prior;
    all_inf_trial_idx(:,2) = all_trans_inf_types_idx.novel_known_idx + trial_num_prior;
    all_inf_trial_idx(:,3) = all_trans_inf_types_idx.known_novel_idx + trial_num_prior;
    all_inf_trial_idx(:,4) = all_trans_inf_types_idx.known_known_idx + trial_num_prior;

        %novel-novel, novel-known, known-novel, known-known
        for k = 1:size(all_inf_trial_idx,2)
            inf_trial_types_prim_corr(i,k+1) = nanmean(experimental_data(intersect(all_inf_trial_idx(:,k), find(experimental_data(:,36) == 1)), 39));
            inf_trial_types_sec_corr(i,k+1) = nanmean(experimental_data(intersect(all_inf_trial_idx(:,k), find(experimental_data(:,36) == 2)), 39));
        end

        results(i,56:59) = inf_trial_types_prim_corr(i,2:end);
        results(i,60:63) = inf_trial_types_sec_corr(i,2:end);

    end
end

n_subjects = i;

%% write task data to more handy format
res_to_plot = [results(:,3) results(:,35) results(:,44) results(:,50)];
nanmean(res_to_plot)
nanstd(res_to_plot)

%experience probes: overall, primary, secondary - prior learning, transfer
exp_res_to_plot = [results(:,3) results(:,5) results(:,7) results(:,44) results(:,46) results(:,48)];
nanmean(exp_res_to_plot)
nanstd(exp_res_to_plot)

%inference probes: overall, primary, secondary - prior learning, transfer
inf_to_plot = [results(:,35) results(:,39) results(:,41) results(:,50) results(:,52) results(:,54)];
nanmean(inf_to_plot)
nanstd(inf_to_plot)


%inference probe types during transfer learning
%novel-novel, novel-known, known-novel, known-known
%4-cycle, 6-clique
inf_types_trans_to_plot_from_novel = [NaN(size(results(:,56))) results(:,56) results(:,60) ...
                                      NaN(size(results(:,56))) results(:,57) results(:,61)];
nanmean(inf_types_trans_to_plot_from_novel)
nanstd(inf_types_trans_to_plot_from_novel)

inf_types_trans_to_plot_to_novel = [NaN(size(results(:,56))) results(:,58) results(:,62) ...
                                    NaN(size(results(:,56))) results(:,59) results(:,63)];


nanmean(inf_types_trans_to_plot_to_novel)
nanstd(inf_types_trans_to_plot_to_novel)


%% write data to long format/csv files
if write_data == 1
    cd ..
        
    varNames_agg = {'SubID','subject', 'correct', 'total_trials', 'trial_type', 'condition', ...
        'trial_type_non_rec', 'condition_non_rec', 'sub_idx'};
    
    varNames_joint_agg = {'SubID','subject', 'correct', 'total_trials', 'trial_type', 'condition', ...
        'trial_type_non_rec', 'condition_non_rec', 'probe_type', 'sub_idx'};

    %% recode sub idx to accomodate missing subject
        
    %exp probes transfer
    new_sub_idx_all_trans_exp = recode_sub_idx(exp_trans_aggregated_data_file_final);
    exp_trans_aggregated_data_file_final(:,9) = new_sub_idx_all_trans_exp;
    
    long_data = array2table(exp_trans_aggregated_data_file_final,'VariableNames',varNames_agg);
    writetable(long_data,'exp_trans_aggregated_data_file_MEG.csv','Delimiter',',');
    
    
    %inf probes transfer
    new_sub_idx_all_trans_inf = recode_sub_idx(inf_trans_aggregated_data_file_final);
    inf_trans_aggregated_data_file_final(:,9) = new_sub_idx_all_trans_inf;
    
    long_data = array2table(inf_trans_aggregated_data_file_final,'VariableNames',varNames_agg);
    writetable(long_data,'inf_trans_aggregated_data_file_MEG.csv','Delimiter',',');


    %joint data transfer
    new_sub_idx_all_trans_joint = recode_sub_idx(joint_trans_aggregate_data_file_final);
    joint_trans_aggregate_data_file_final(:,10) = new_sub_idx_all_trans_joint;
    
    long_data = array2table(joint_trans_aggregate_data_file_final,'VariableNames',varNames_joint_agg);
    writetable(long_data,'joint_trans_aggregate_data_file_MEG.csv','Delimiter',',');
    
end

%sort results (descending according to subID)
results_unsorted = results;
 

%%%%%%%%
%% Plots
cd ../plots/

%specify colors
cols = [];

cols.k = [0 0 0];
cols.b = [0 .058 .686];
cols.y = [1  .828 0];
cols.grey = [0.7843 0.7843 0.7843];
cols.dgrey = [0.1922 0.2000 0.2078];
cols.green = [0 186 85]/255;
cols.lblue = [10 118 194]/255;
cols.ytrend = [150 150 105]/255;
cols.btrend = [110 110 150]/255;
cols.gtrend = [80 120 90]/255;
cols.purple = [151 99 179]/255;
cols.dpurple = [0.400 0.100 0.500];
cols.dyellow = [0.9290 0.6940 0.1250];
cols.dred = [0.6350 0.0780 0.1840];
cols.lgreen = [0.4660 0.6740 0.1880];

cols.dblue = [60 54 152]/255;
cols.magenta = [178 45 110]/255;
cols.dorange = [240 86 32]/255;
cols.gold = [252, 183, 30]/255;

cols.cream = [220 190 110]/255;
cols.lyellow = [254 153 41]/255;
cols.medorange = [217 95 14]/255;
cols.dred = [153 52 4]/255;



%% Averages Broken down for conditions 
markersize = 150;

Labels_prior = {'4-cycle prior - 4-cycle probe',  '6-bridge prior - 4-line probe', ...
                '4-cycle prior - 6-line probe', '6-bridge prior - 6-bridge probe'};
Labels_trans = {'4-cycle prior - 4-cycle probe', '6-bridge prior - 4-cycle probe', ...
                '4-cycle prior - 6-bridge probe', '6-bridge prior - 6-bridge probe'};


h = figure;
%prior learning - experience probes
subplot(1,2,1)
avg_bar_scatter(results, exp_res_to_plot, markersize, Labels_prior, cols, [2 3], 1, 1)
ylabel('Probability Correct','FontSize',26,'FontName', 'Arial')


%prior learning - inference probes
subplot(1,2,2)
avg_bar_scatter(results, inf_to_plot, markersize, Labels_prior, cols, [2 3], 1, 1)

if save_plots == 1
    screen_size = get(0, 'ScreenSize');
    origSize = get(h, 'Position'); % grab original on screen size
    set(h, 'Position', [0 0 screen_size(3) screen_size(4)/2 ] ); %set to scren size
    set(h,'PaperPositionMode','auto') %set paper pos for printing
    ax = h;
    exportgraphics(ax,'fig_pcorrect_prior.png','Resolution',1200)
    set(h,'Position', origSize) %set back to original dimensions
end


%% Figure 2D

h = figure;
%transfer learning - experience probes
subplot(1,2,1)
avg_bar_scatter(results, exp_res_to_plot, markersize, Labels_trans, cols, [5 6], 2, 1)
ylabel('Probability Correct','FontSize',26,'FontName', 'Arial')

%transfer learning - inference probes
subplot(1,2,2)
avg_bar_scatter(results, inf_to_plot, markersize, Labels_trans, cols, [5 6], 2, 1)

if save_plots == 1

    screen_size = get(0, 'ScreenSize');
    origSize = get(h, 'Position'); % grab original on screen size
    set(h, 'Position', [0 0 screen_size(3) screen_size(4)/2 ] ); %set to scren size
    set(h,'PaperPositionMode','auto') %set paper pos for printing
    ax = h;
    exportgraphics(ax,'fig_pcorrect_transfer.png','Resolution',1200)
    set(h,'Position', origSize) %set back to original dimensions
end


% %% broken down for transfer learning inference probes 
% 
% %inference probe types during transfer learning
% %novel-novel, novel-known, known-novel, known-known
% %4-cycle, 6-clique
% 
% h = figure;
% t = tiledlayout(2,2,'TileSpacing','Compact');
% 
% nexttile
% avg_bar_scatter(results, inf_types_trans_to_plot_from_novel, markersize, Labels_trans, cols, [2 3], 2, 2)
% title('Novel->Novel','FontSize',22,'FontName', 'Arial');
% ylabel('Probability Correct','FontSize',26,'FontName', 'Arial')
% 
% nexttile
% avg_bar_scatter(results, inf_types_trans_to_plot_from_novel, markersize, Labels_trans, cols, [5 6], 2, 2)
% title('Novel->Known','FontSize',22,'FontName', 'Arial');
% 
% nexttile
% avg_bar_scatter(results, inf_types_trans_to_plot_to_novel, markersize, Labels_trans, cols, [2 3], 2, 1)
% title('Known->Novel','FontSize',22,'FontName', 'Arial');
% ylabel('Probability Correct','FontSize',26,'FontName', 'Arial')
% 
% nexttile
% avg_bar_scatter(results, inf_types_trans_to_plot_to_novel, markersize, Labels_trans, cols, [5 6], 2, 1)
% title('Known->Known','FontSize',22,'FontName', 'Arial');
% 
% if save_plots == 1
% 
%     screen_size = get(0, 'ScreenSize');
%     origSize = get(h, 'Position'); % grab original on screen size
%     set(h, 'Position', [0 0 screen_size(3)/1.3 screen_size(4)/1 ] ); %set to scren size
%     set(h,'PaperPositionMode','auto') %set paper pos for printing
%     % saveas(h, 'fig_trajectories.png') % save figure
%     ax = h;
%     exportgraphics(ax,'fig_pcorrect_transfer_inf_types_SEM.png','Resolution',1200)
% 
%     set(h,'Position', origSize) %set back to original dimensions
% end



%% Supp Fig 1
condition_labels = results(:,8);

all_probes_to_plot = (exp_res_to_plot + inf_to_plot)/2;

% Calculate the percentiles - only 4-cyle performance in transfer
q50_1 = prctile(nanmean(all_probes_to_plot(condition_labels==1,5),2), 50);
q50_2 = prctile(nanmean(all_probes_to_plot(condition_labels==2,5),2), 50);

part1_1 = find(nanmean(all_probes_to_plot(:,5),2) <= q50_1 & condition_labels==1);
part3_1 = find(nanmean(all_probes_to_plot(:,5),2) > q50_1 & condition_labels==1);

part1_2 = find(nanmean(all_probes_to_plot(:,5),2) <= q50_2 & condition_labels==2);
part3_2 = find(nanmean(all_probes_to_plot(:,5),2) > q50_2 & condition_labels==2);

results_1 = results([part1_1; part1_2],:);
results_3 = results([part3_1; part3_2],:);

hi_subs_idx = results_3(:,1);
low_subs_idx = results_1(:,1);

exp_res_to_plot_1 = exp_res_to_plot([part1_1; part1_2],:);
exp_res_to_plot_3 = exp_res_to_plot([part3_1; part3_2],:);

inf_to_plot_1 = inf_to_plot([part1_1; part1_2],:);
inf_to_plot_3 = inf_to_plot([part3_1; part3_2],:);




h = figure;
t = tiledlayout(3,2, 'TileSpacing','loose','Padding','tight')

%transfer learning - experience probes
nexttile
avg_bar_scatter(results, exp_res_to_plot, markersize, Labels_trans, cols, [5 6], 2, 2)

%transfer learning - inference probes
nexttile
avg_bar_scatter(results, inf_to_plot, markersize, Labels_trans, cols, [5 6], 2, 2)



nexttile
%transfer learning - experience probes
avg_bar_scatter(results_3, exp_res_to_plot_3, markersize, Labels_trans, cols, [5 6], 2, 2)
% ylabel('Probability Correct','FontSize',30,'FontName', 'Arial')
title('High Performers','FontSize',30,'FontName', 'Arial')

nexttile
%transfer learning - inference probes
avg_bar_scatter(results_3, inf_to_plot_3, markersize, Labels_trans, cols, [5 6], 2, 2)
title('High Performers','FontSize',30,'FontName', 'Arial')

nexttile
%transfer learning - experience probes
avg_bar_scatter(results_1, exp_res_to_plot_1, markersize, Labels_trans, cols, [5 6], 2, 1)
title('Low Performers','FontSize',30,'FontName', 'Arial')

nexttile
%transfer learning - inference probes
avg_bar_scatter(results_1, inf_to_plot_1, markersize, Labels_trans, cols, [5 6], 2, 1)
title('Low Performers','FontSize',30,'FontName', 'Arial')
ylabel(t,'Probability Correct', 'FontSize',40,'FontName', 'Arial')


if save_plots == 1
    screen_size = get(0, 'ScreenSize');
    origSize = get(h, 'Position'); % grab original on screen size
    set(h, 'Position', [0 0 screen_size(3)/1.3 screen_size(4)/1 ] ); %set to scren size
    set(h,'PaperPositionMode','auto') %set paper pos for printing
    ax = h;
    exportgraphics(ax,'fig_pcorrect_transfer_HILO.png','Resolution',1200)

    set(h,'Position', origSize) %set back to original dimensions
end





%% write subgroup datasets to csv
if write_data == 1
    cd ../data/
        
    varNames_agg = {'SubID','subject', 'correct', 'total_trials', 'trial_type', 'condition', ...
        'trial_type_non_rec', 'condition_non_rec', 'sub_idx'};
    
    varNames_joint_agg = {'SubID','subject', 'correct', 'total_trials', 'trial_type', 'condition', ...
        'trial_type_non_rec', 'condition_non_rec', 'probe_type', 'sub_idx'};
    
    
   

    %% recode sub idx to accomodate missing subject
        

    %exp probes transfer
    all_hi_idx = ismember(exp_trans_aggregated_data_file_final(:,1),hi_subs_idx);
    all_low_idx = ismember(exp_trans_aggregated_data_file_final(:,1),low_subs_idx);

    exp_trans_aggregated_data_file_final_HI = exp_trans_aggregated_data_file_final(all_hi_idx,:);
    new_sub_idx_all_trans_exp = recode_sub_idx(exp_trans_aggregated_data_file_final_HI);
    exp_trans_aggregated_data_file_final_HI(:,9) = new_sub_idx_all_trans_exp;

    exp_trans_aggregated_data_file_final_LO = exp_trans_aggregated_data_file_final(all_low_idx,:);
    new_sub_idx_all_trans_exp = recode_sub_idx(exp_trans_aggregated_data_file_final_LO);
    exp_trans_aggregated_data_file_final_LO(:,9) = new_sub_idx_all_trans_exp;

    long_data_HI = array2table(exp_trans_aggregated_data_file_final_HI,'VariableNames',varNames_agg);
    writetable(long_data_HI,'exp_trans_aggregated_data_file_MEG_HI.csv','Delimiter',',');
    long_data_LO = array2table(exp_trans_aggregated_data_file_final_LO,'VariableNames',varNames_agg);
    writetable(long_data_LO,'exp_trans_aggregated_data_file_MEG_LO.csv','Delimiter',',');

    
    %inf probes transfer
    all_hi_idx = ismember(inf_trans_aggregated_data_file_final(:,1),hi_subs_idx);
    all_low_idx = ismember(inf_trans_aggregated_data_file_final(:,1),low_subs_idx);

    inf_trans_aggregated_data_file_final_HI = inf_trans_aggregated_data_file_final(all_hi_idx,:);
    new_sub_idx_all_trans_inf = recode_sub_idx(inf_trans_aggregated_data_file_final_HI);
    inf_trans_aggregated_data_file_final_HI(:,9) = new_sub_idx_all_trans_inf;

    inf_trans_aggregated_data_file_final_LO = inf_trans_aggregated_data_file_final(all_low_idx,:);
    new_sub_idx_all_trans_inf = recode_sub_idx(inf_trans_aggregated_data_file_final_LO);
    inf_trans_aggregated_data_file_final_LO(:,9) = new_sub_idx_all_trans_inf;

    long_data_HI = array2table(inf_trans_aggregated_data_file_final_HI,'VariableNames',varNames_agg);
    writetable(long_data_HI,'inf_trans_aggregated_data_file_MEG_HI.csv','Delimiter',',');
    long_data_LO = array2table(inf_trans_aggregated_data_file_final_LO,'VariableNames',varNames_agg);
    writetable(long_data_LO,'inf_trans_aggregated_data_file_MEG_LO.csv','Delimiter',',');
  

    %joint data transfer
    all_hi_idx = ismember(joint_trans_aggregate_data_file_final(:,1),hi_subs_idx);
    all_low_idx = ismember(joint_trans_aggregate_data_file_final(:,1),low_subs_idx);

    joint_trans_aggregate_data_file_final_HI = joint_trans_aggregate_data_file_final(all_hi_idx,:);
    new_sub_idx_all_trans_joint = recode_sub_idx(joint_trans_aggregate_data_file_final_HI);
    joint_trans_aggregate_data_file_final_HI(:,10) = new_sub_idx_all_trans_joint;

    joint_trans_aggregate_data_file_final_LO = joint_trans_aggregate_data_file_final(all_low_idx,:);
    new_sub_idx_all_trans_joint = recode_sub_idx(joint_trans_aggregate_data_file_final_LO);
    joint_trans_aggregate_data_file_final_LO(:,10) = new_sub_idx_all_trans_joint;


    long_data_HI = array2table(joint_trans_aggregate_data_file_final_HI,'VariableNames',varNames_joint_agg);
    writetable(long_data_HI,'joint_trans_aggregate_data_file_MEG_HI.csv','Delimiter',',');
    long_data_LO = array2table(joint_trans_aggregate_data_file_final_LO,'VariableNames',varNames_joint_agg);
    writetable(long_data_LO,'joint_trans_aggregate_data_file_MEG_LO.csv','Delimiter',',');

end






