%% Perform second-level successor decoding analysis

clear all;close all;clc;

addpath('../functions')
addpath('../MatFunc/misc/')

format compact

exclusion_crit = 0;

meg_SpecifySubjects

%% settings
smoothing_fact_plots = 5; %smoothing in plots

chunk_num_to_comp = 80; %number of trials for early vs late learning

load(['../data/' 'is.mat'])
all_subjects = is.fnSID;

included = [];
for i = 1:size(sub_list,2)
    sub_include_tmp = find(strcmp(sub_list(i), all_subjects));
    included = [included; sub_include_tmp];
end


sub_list_clean = sub_list;

for i = 1:size(sub_list_clean,2)
    if mod(str2double(sub_list_clean{i}(end)),2) == 1
        condition(i) = 1;
    elseif mod(str2double(sub_list_clean{i}(end)),2) == 0
        condition(i) = 2;
    end
end


%% get decoder data
cd('../data/Successor_decoding/')
all_data = dir('*_lasso_tbt_decoding_succ_state_transfer_learning_timepoints_allvsone_transfer_learning_set.mat');

all_data_clean = [];
all_subjects = [];
for i = 1:size(all_data,1)
    if ismember(all_data(i).name(1:3), sub_list_clean)
       all_data_clean = [all_data_clean; all_data(i)];
       all_subjects = [all_subjects; str2double(all_data(i).name(1:3))];
    end
end

condition_idx = find(ismember(str2double(sub_list_clean), all_subjects));
condition = condition(condition_idx);


clear betas_feature1_succ
clear betas_feature2_succ

for iSj = 1:size(all_data_clean,1)
    
    decoders_tmp = load(all_data_clean(iSj).name);
    
    %% next state - successor state prediction
    succ_feature1_prediction_acc = decoders_tmp.feature1_prediction_acc_succ;
    succ_feature2_prediction_acc = decoders_tmp.feature2_prediction_acc_succ;
    
    betas_feature1_succ(iSj,:,:) = succ_feature1_prediction_acc;
    betas_feature2_succ(iSj,:,:) = succ_feature2_prediction_acc;

end


%% average successor state prediction
clear betas_feature1_succ_bc
clear betas_feature2_succ_bc

%subtract baseline (pre-stim onset) average
for k = 1:size(betas_feature1_succ,1)
    for j = 1:size(betas_feature1_succ,2)
        betas_feature1_succ_bc(k,j,:) = betas_feature1_succ(k,j,:) - nanmean(betas_feature1_succ(k,j,1:20));
        betas_feature2_succ_bc(k,j,:) = betas_feature2_succ(k,j,:) - nanmean(betas_feature2_succ(k,j,1:20));
    end
end

%Overall
succ_pred_means_both(1,:) = squeeze(nanmean(nanmean(betas_feature1_succ_bc,1)));
succ_pred_means_both(2,:) = squeeze(nanmean(nanmean(betas_feature2_succ_bc,1)));

% SEMs
succ_pred_sem_both(1,:) = nanstd(squeeze(nanmean(betas_feature1_succ_bc,2)))./sqrt(size(betas_feature1_succ_bc,1));
succ_pred_sem_both(2,:) = nanstd(squeeze(nanmean(betas_feature2_succ_bc,2)))./sqrt(size(betas_feature2_succ_bc,1));

%% overall, test vs 0

% Define parameters
n_perm = 1000;         % Number of permutations
alpha_level = 0.05;    % Cluster-forming threshold (uncorrected)
two_sided = false;      % Two-tailed test

% Initialize results
t0_succ = zeros(2, size(betas_feature1_succ_bc, 3));  % Store t-values
t0_succ_sig = zeros(2, size(betas_feature1_succ_bc, 3));  % Significant timepoints

% Loop over the two feature conditions
for k = 1:2
    if k == 1
        data = squeeze(nanmean(betas_feature1_succ_bc, 2));  % (subjects x timepoints)
    else
        data = squeeze(nanmean(betas_feature2_succ_bc, 2));  % (subjects x timepoints)
    end

    % Run the custom cluster-based permutation test
    [clusters, p_values, t_sums, permutation_distribution] = ...
        cluster_perm_ttest(data, n_perm, alpha_level, two_sided);

    p_values
    % Store t-values for reference (not directly used for significance)
    [~, ~, ~, stats] = ttest(data, 0);
    t0_succ(k, :) = stats.tstat;

    % Mark significant timepoints based on cluster p-values
    sig_mask = zeros(1, size(data, 2));  % Initialize significance mask
    for c = 1:length(clusters)
        if p_values(c) < alpha_level
            sig_mask(clusters{c}) = 1;
        end
    end
    t0_succ_sig(k, :) = sig_mask;
end


%cut to right length
t0_succ_sig = t0_succ_sig(:,21:end,:);

succ_pred_means_both = succ_pred_means_both(:,21:end);
succ_pred_sem_both = succ_pred_sem_both(:,21:end);


%% Plots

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


%% overall - Fig 4
ylims_overall = [-.01 .015];

g = figure
t = tiledlayout(1,1, 'TileSpacing', 'loose', 'Padding', 'tight');

nexttile(t, 1)
shadedErrorBar(1:size(succ_pred_means_both,2), smooth(succ_pred_means_both(1,:),smoothing_fact_plots), smooth(succ_pred_sem_both(1,:),smoothing_fact_plots), {'Color', cols.lgreen}, 1);hold on
shadedErrorBar(1:size(succ_pred_means_both,2), smooth(succ_pred_means_both(2,:),smoothing_fact_plots), smooth(succ_pred_sem_both(2,:),smoothing_fact_plots), {'Color', cols.dgrey}, 1);hold on


xlim([1 size(succ_pred_means_both,2)])
xticks(1:20:size(succ_pred_means_both,2))
xticklabels([0:.2:.8])
set(gca, 'FontSize', 26);

ylim(ylims_overall)

set(gca, 'TickDir', 'out')
set(gca, 'color', 'w')
box off

yline(0, '-','LineWidth',2)
set(findobj(gca, 'type', 'line'),'linew',2)
set(gca,'TickLength',[0.001, 0.01])
ylabel({'\Delta Predicted probability' ; '[vs pre-stimulus onset]'},'FontSize', 30)

if sum(t0_succ_sig(1,:)==1) ~= 0
    plot(find(t0_succ_sig(1,:)==1),ylims_overall(2)-.001,'g.','LineWidth',10)
end

if sum(t0_succ_sig(2,:)==1) ~= 0
    plot(find(t0_succ_sig(2,:)==1),ylims_overall(2)-.002,'k.','LineWidth',10)
end

xlabel(t, "Time from stimulus onset (sec)", 'FontSize', 30)

cd ./plots/

exportFileName = ['successor_decoding_clusterbased_Fig4.png'];

exportWidth = 1200; % Specify the width in pixels
exportHeight = 800; % Specify the height in pixels
exportResolution = 300; % Specify the resolution in DPI (dots per inch)

% Resize the figure to the specified dimensions
fig = gcf;
fig.Position(3) = exportWidth;
fig.Position(4) = exportHeight;

% Export the graphics to a high-resolution PNG file
print(fig, exportFileName, '-dpng', ['-r', num2str(exportResolution)]);



