%% Perform second-level RSA --> similarity between stimuli on graph factors

%clear all; close all; clc
format compact

%% settings
exclusion_crit = 0; %only subjects with less than 5mm, 6mm or 8mm movement in all runs, or 0 = all subjects used
meg_SpecifySubjects

load(['../data/' 'is.mat'])

save_plots = 0;
run_perm_test = 1; %run permutation test or load perm data?
smoothing_fact_plots = 25; %smoothing in plots
ms_temporal_smoothing = 25; %smoothing of neural data

dependent_samples = 0;
p_threshold = 0.05;
num_permutations = 1000;
two_sided = true;
num_clusters = Inf;

ortho = 1; %regress out across-factor similarity

ylims = [-.025 .025];
ylims_diff = [-.05 .04];

addpath(['..', filesep, 'data'])
addpath(genpath(['..', filesep, 'MatFunc']))
addpath(genpath(['..', filesep, 'functions']))

%% load data
data_dir = ['..', filesep, 'data/RSA/'];

all_subjects = is.fnSID;

included = [];
for i = 1:size(sub_list,2)
    sub_include_tmp = find(strcmp(sub_list(i), all_subjects));
    included = [included; sub_include_tmp];
end


RSA_res = load([data_dir, 'rsa_within_PRE_POST_localizer_PCA_indiv_20_PCs.mat']);
RSA_res = RSA_res.RDM;

%prepare RDM data
RSA_res = RSA_res(:,included,:,:,:,:);


%only use included subjects       
sub_list_clean = sub_list;
condition = [];

for i = 1:size(sub_list_clean,2)
    if mod(str2double(sub_list_clean{i}(end)),2) == 1
        condition(i) = 1;
    elseif mod(str2double(sub_list_clean{i}(end)),2) == 0
        condition(i) = 2;
    end
end

%load explained variance
exp_variance_PCA_tmp = load('exp_variance_PCA.mat');
exp_variance_PCA = exp_variance_PCA_tmp.all_exp_var;
exp_variance_PCA = exp_variance_PCA(:,included,:);

%% compute weighted average for PCs (weighted by explained variance)
[nPCs, nSubjects, nPhases] = size(exp_variance_PCA); 
nTimepoints = size(RSA_res, 6); 

% Initialize storage for weighted averages
PC_avg = zeros(nSubjects, 20, 20, 101, nPhases);

% Variance threshold
variance_threshold = 80; % Minimum variance explained in %

for phase = 1:nPhases
    for subj = 1:nSubjects
        % Get cumulative explained variance for this subject and phase
        cumVar = cumsum(exp_variance_PCA(:, subj, phase)); % 20 x 1
        
        % Find the number of PCs needed to explain at least 80% variance
        numPCs = find(cumVar >= variance_threshold, 1, 'first');
        
        % Extract relevant PCs and their variance weights
        explained_var = exp_variance_PCA(1:numPCs, subj, phase); % Only selected PCs
        weights = explained_var / sum(explained_var); % Normalize weights

        % Extract PC time series (RSA_res(phase, subj, :, :, PCs, Timepoints))
        PC_timeseries = squeeze(RSA_res(phase, subj, :, :, 1:numPCs, :)); % (20, 20, numPCs, 101)

        % Compute average across PCs (no weighting according to explained
        % variance)
        PC_avg(subj, :, :, :, phase) = squeeze(mean(PC_timeseries,3));

        numPCs_all(phase, subj) = numPCs;
    end
end
 
%compute PRE-POST difference and convert to similarity
RSA_diff_raw = -1 * ((PC_avg(:,:,:,:,2) - 1) - (PC_avg(:,:,:,:,1) - 1));

RSA_diff_raw = squeeze(RSA_diff_raw);

%smoothing of RDM with across time with Gaussian kernel
for i = 1:size(RSA_diff_raw,1)
    RSA_diff(i,:,:,:) = smoothRDM(squeeze(RSA_diff_raw(i,:,:,:)),ms_temporal_smoothing);
end

%% Relate model and data RDMs

% set up model RDMs
four_state_prior_idx = 1:4;
six_state_prior_idx = 5:10;
four_state_trans_idx = 11:14;
six_state_trans_idx = 15:20;

meg_mk_RDMs

%% run stats and plot results
rdm_corr = [];

%set up design matrices for different effects of interest
if ortho == 0
    design_mat = [within_factor_four_RDM(:) within_factor_six_RDM(:) ...
        factor_confusion_four_RDM(:) factor_confusion_six_RDM(:) squash(ones(20))];
elseif ortho == 1
    design_mat = [within_factor_four_RDM(:) within_factor_six_RDM(:) squash(ones(20))];
end

design_mat_conf = [factor_confusion_four_RDM(:) factor_confusion_six_RDM(:) squash(ones(20))];

peak_data = [];
%compute correlation of model and data RDM
for i = 1:size(RSA_diff,1)
    for k = 1:size(RSA_diff,4)
        
        %prepare data slice
        data_tmp = reshape(squeeze(RSA_diff(i,:,:,k)),1,[]);
        
        if ortho == 1
            %regress out factor confusion
            beta_conf = pinv(design_mat_conf) * data_tmp';
            res = data_tmp' - design_mat_conf * beta_conf;
            data = res;
        else
            data = data_tmp;
        end
        
        %compute Kendall's Tau for model and data RDM
        for j = 1:size(design_mat,2)
            rdm_corr(i,j,k) = rankCorr_Kendall_taua(data,design_mat(:,j));
        end
    end
end

%% permutation tests -- cluster-based permutation test
if run_perm_test == 1

    for k = 1:2
        data_cond_1_tmp = squeeze(rdm_corr(condition==1, k, :));
        data_cond_1 = permute(data_cond_1_tmp, [2, 1]); 
        
        data_cond_2_tmp = squeeze(rdm_corr(condition==2, k, :));
        data_cond_2 = permute(data_cond_2_tmp, [2, 1]); 

        % Run the permutation test
        [clusters, p_values, t_sums, permutation_distribution] = ...
            permutest(data_cond_1, data_cond_2, dependent_samples, ...
                      p_threshold, num_permutations, two_sided, num_clusters);
p_values
        if k == 1
            all_t_comp_4_factor_perms = permutation_distribution;

            all_t_comp_4_factor_sig = zeros(1, 101);
            all_t_comp_4_factor_sig(clusters{1,1}) = 1;

            data_cond_1_1 = data_cond_1;
            data_cond_2_1 = data_cond_2;
            
        else
            all_t_comp_6_factor_perms = permutation_distribution;


            all_t_comp_6_factor_sig = zeros(1, 101);
            all_t_comp_6_factor_sig(clusters{1,1}) = 1;

            data_cond_1_2 = data_cond_1;
            data_cond_2_2 = data_cond_2;
        end

    end

    %ANOVA for the interaction (timepoints, subjects, measures)
    data_cond_1_combined = cat(3, data_cond_1_1, data_cond_1_2);
    data_cond_2_combined = cat(3, data_cond_2_1, data_cond_2_2);    

    
    % Run the permutation ANOVA
    [anova_clusters, anova_p_values, F_vals, anova_permutation_distribution] = permutest_anova(data_cond_1_combined, data_cond_2_combined, ...
        p_threshold, num_permutations, ...
        num_clusters, condition);

     all_F_sig = zeros(1, 101);
     all_F_sig(anova_clusters{1,1}) = 1;

     all_F_perms = anova_permutation_distribution;

     %save the data
     save('cluster_data_RSA_noPCweighting.mat', 'all_F_perms', 'all_F_sig', ...
         'all_t_comp_4_factor_perms', 'all_t_comp_4_factor_sig', ...
         'all_t_comp_6_factor_perms', 'all_t_comp_6_factor_sig')

else
    perm_data = load('cluster_data_RSA.mat');

    all_F_sig = perm_data.all_F_sig;
    all_t_comp_4_factor_sig = perm_data.all_t_comp_4_factor_sig;
    all_t_comp_6_factor_sig = perm_data.all_t_comp_6_factor_sig;

end



%% Means
clear rdm_corr_mn
clear rdm_corr_sem

%condition1
rdm_corr_mn(1,:) = nanmean(rdm_corr(condition==1,1,:));%4-factor
rdm_corr_mn(2,:) = nanmean(rdm_corr(condition==1,2,:));%6-factor

%condition2
rdm_corr_mn(3,:) = nanmean(rdm_corr(condition==2,1,:));%4-factor
rdm_corr_mn(4,:) = nanmean(rdm_corr(condition==2,2,:));%6-factor

%% SEMs
%condition1
rdm_corr_sem(1,:) = nanstd(rdm_corr(condition==1,1,:))./sqrt(size(rdm_corr(condition==1,1,:),1));
rdm_corr_sem(2,:) = nanstd(rdm_corr(condition==1,2,:))./sqrt(size(rdm_corr(condition==1,2,:),1));

%condition2
rdm_corr_sem(3,:) = nanstd(rdm_corr(condition==2,1,:))./sqrt(size(rdm_corr(condition==2,1,:),1));
rdm_corr_sem(4,:) = nanstd(rdm_corr(condition==2,2,:))./sqrt(size(rdm_corr(condition==2,2,:),1));


%% Mean difference + SE of diff

%difference between conditions on graph factors
rdm_corr_diff(1,:) = rdm_corr_mn(1,:) - rdm_corr_mn(3,:);%4-factor
rdm_corr_diff(2,:) = rdm_corr_mn(2,:) - rdm_corr_mn(4,:);%6-factor


rdm_corr_diff_sem(1,:) = sqrt( ([nanstd(rdm_corr(condition==1,1,:)).^2 / size(rdm_corr(condition==1,1,:),1)] ...
    + [nanstd(rdm_corr(condition==2,1,:)).^2 / size(rdm_corr(condition==2,1,:),1)]) );

rdm_corr_diff_sem(2,:) = sqrt( ([nanstd(rdm_corr(condition==1,2,:)).^2 / size(rdm_corr(condition==1,2,:),1)] ...
    + [nanstd(rdm_corr(condition==2,2,:)).^2 / size(rdm_corr(condition==2,2,:),1)]) );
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


%% Plot RDM correlations
figure
g = tiledlayout(1,2, 'TileSpacing', 'loose', 'Padding', 'tight');

nexttile(g)
shadedErrorBar(1:101, smooth(rdm_corr_mn(1,:),smoothing_fact_plots), smooth(rdm_corr_sem(1,:),smoothing_fact_plots), {'Color', cols.green}, 1); hold on
shadedErrorBar(1:101, smooth(rdm_corr_mn(3,:),smoothing_fact_plots), smooth(rdm_corr_sem(3,:),smoothing_fact_plots), {'Color', cols.gtrend}, 1);

xlim([1 size(rdm_corr_mn,2)])
xticks(1:10:size(rdm_corr_mn,2))
xticklabels([-0.2:.1:-0.1 0 0.1:.1:.8])
set(gca, 'FontSize', 18);
ylim(ylims)
yticks([ylims(1):.0125:ylims(2)]);

set(gca, 'TickDir', 'out')
set(gca, 'color', 'w')
box off
yline(0, '-')
xline(21, ':')
set(gca, 'TickDir', 'out')
set(gca, 'color', 'w')
set(findobj(gca, 'type', 'line'),'linew',2)
set(gca, 'Color', 'white')

if sum(all_F_sig==1) ~= 0
    firstIndex = find(all_F_sig == 1, 1, 'first');
    lastIndex = find(all_F_sig == 1, 1, 'last');
    
    line([firstIndex, lastIndex], [ylims(2) - 0.002, ylims(2) - 0.002], 'Color', 'g', 'LineWidth', 4);
end

if sum(all_t_comp_4_factor_sig==1) ~= 0
    plot(find(all_t_comp_4_factor_sig==1),ylims(2)-.004,'g.','LineWidth',8)
end


% if sum(all_t0_4_factor_sig(1,:)==1) ~= 0
%     plot(find(all_t0_4_factor_sig(1,:)==1),ylims(2)-.006,'gx','LineWidth',2)
% end

box off
set(gca,'TickLength',[0.001, 0.01])
subtitle('4-state graph factor','FontSize', 30)

nexttile(g)
shadedErrorBar(1:101, smooth(rdm_corr_mn(2,:),smoothing_fact_plots), smooth(rdm_corr_sem(2,:),smoothing_fact_plots), {'Color', cols.grey}, 1);hold on
shadedErrorBar(1:101, smooth(rdm_corr_mn(4,:),smoothing_fact_plots), smooth(rdm_corr_sem(4,:),smoothing_fact_plots), {'Color', cols.k}, 1);

xlim([1 size(rdm_corr_mn,2)])
xticks(1:10:size(rdm_corr_mn,2))
xticklabels([-0.2:.1:-0.1 0 0.1:.1:.8])
set(gca, 'FontSize', 18);
ylim(ylims)
yticks([ylims(1):.0125:ylims(2)]);
set(gca, 'TickDir', 'out')
set(gca, 'color', 'w')
box off
yline(0, '-')
xline(21, ':')
set(gca, 'TickDir', 'out')
set(gca, 'color', 'w')
set(findobj(gca, 'type', 'line'),'linew',2)
yticks([])
set(gca, 'Color', 'white')

if sum(all_F_sig==1) ~= 0
    firstIndex = find(all_F_sig == 1, 1, 'first');
    lastIndex = find(all_F_sig == 1, 1, 'last');
    
    line([firstIndex, lastIndex], [ylims(2) - 0.002, ylims(2) - 0.002], 'Color', 'k', 'LineWidth', 4);
end

if sum(all_t_comp_6_factor_sig==1) ~= 0
    plot(find(all_t_comp_6_factor_sig==1),ylims(2)-.004,'k.','LineWidth',8)
end


% if sum(all_t0_6_factor_sig(2,:)==1,2) ~= 0
%     plot(find(all_t0_6_factor_sig(2,:)==1),ylims(2)-.006,'kx','LineWidth',2)
% end


box off
set(gca,'TickLength',[0.001, 0.01])
subtitle('6-state graph factor','FontSize', 30)



%% Plot RDM correlations - Fig 3D
rdg = figure
gg = tiledlayout(1,1, 'TileSpacing', 'loose', 'Padding', 'tight');


nexttile(gg)
shadedErrorBar(1:101, smooth(rdm_corr_mn(1,:) - rdm_corr_mn(3,:),smoothing_fact_plots), smooth(rdm_corr_diff_sem(1,:),smoothing_fact_plots), {'Color', cols.green}, 1); hold on
shadedErrorBar(1:101, smooth(rdm_corr_mn(2,:) - rdm_corr_mn(4,:),smoothing_fact_plots), smooth(rdm_corr_diff_sem(2,:),smoothing_fact_plots), {'Color', cols.k}, 1); hold on

xlim([1 size(rdm_corr_mn,2)])
xticks(1:10:size(rdm_corr_mn,2))
xticklabels([-0.2:.1:-0.1 0 0.1:.1:.8])
set(gca, 'FontSize', 30);
ylim(ylims_diff)
yticks([ylims_diff(1):.02:ylims_diff(2)]);
xtickangle(45)

set(gca, 'TickDir', 'out')
set(gca, 'color', 'w')
box off
yline(0, '-', 'LineWidth', 3)
xline(21, ':', 'LineWidth', 3)
set(gca, 'TickDir', 'out')
set(gca, 'color', 'w')
set(findobj(gca, 'type', 'line'),'linew',4)
set(gca, 'Color', 'white')
% subtitle(['PC', num2str(pc_to_plot)],'FontSize', 30)

if sum(all_F_sig==1) ~= 0
    firstIndex = find(all_F_sig == 1, 1, 'first');
    lastIndex = find(all_F_sig == 1, 1, 'last');

    line([firstIndex, lastIndex], [ylims_diff(2) - 0.002, ylims_diff(2) - 0.002], 'Color', cols.gtrend, 'LineWidth', 12);
end
    
    
ylabel(gg, '\Delta Representational Similarity (\tau)','FontSize', 40)
xlabel(gg, 'Time relative to stimulus onset (sec)','FontSize', 40)

if save_plots == 1
    cd ./plots/

    exportFileName = ['RSA_GLM_PCA_clusterbased_noPCweighting.png'];

    exportWidth = 1200; % Specify the width in pixels
    exportHeight = 800; % Specify the height in pixels
    exportResolution = 300; % Specify the resolution in DPI (dots per inch)

    % Resize the figure to the specified dimensions
    fig = gcf;
    fig.Position(3) = exportWidth;
    fig.Position(4) = exportHeight;

    % Export the graphics to a high-resolution PNG file
    print(fig, exportFileName, '-dpng', ['-r', num2str(exportResolution)]);

end
    




