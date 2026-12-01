%% Sensor-level second-level RSA
% Computes similarity between stimuli and relates it to model RDMs

format compact

%% Settings
exclusion_crit = 0; % 0 = all subjects used
meg_SpecifySubjects
load(['../data/' 'is.mat'])

save_plots = 0;
run_perm_test = 1; % run permutation test or load perm data?
smoothing_fact_plots = 25; % smoothing for plotting
ms_temporal_smoothing = 25; % smoothing of neural data

dependent_samples = 0;
p_threshold = 0.05;
num_permutations = 1000;
two_sided = true;
num_clusters = Inf;

ortho = 1; % regress out across-factor similarity
ylims = [-.025 .025];
ylims_diff = [-.06 .06];

addpath(['..', filesep, 'data'])
addpath(genpath(['..', filesep, 'MatFunc']))
addpath(genpath(['..', filesep, 'functions']))

%% Load sensor-level RDM data
data_dir = ['..', filesep, 'data/RSA/'];
all_subjects = is.fnSID;

% Identify included subjects
included = [];
for i = 1:numel(sub_list)
    sub_include_tmp = find(strcmp(sub_list{i}, all_subjects));
    if ~isempty(sub_include_tmp)
        included = [included; sub_include_tmp];
    end
end

% Assign condition based on last digit of subject ID
condition = zeros(1,numel(sub_list));
for i = 1:numel(sub_list)
    subID = sub_list{i};
    last_digit = str2double(subID(end));
    if mod(last_digit,2) == 1
        condition(i) = 1;
    else
        condition(i) = 2;
    end
end



% RSA_res = load([data_dir, 'sensor_level_RSA_l1norm.mat']); % your sensor-level RDM file
RSA_res = load([data_dir, 'sensor_level_RSA_euclidean.mat']); % your sensor-level RDM file

RSA_res = RSA_res.RDM; % assume size: subjects x conditions x conditions x timepoints

% RSA_res: [POST/PRE × subjects × conditions × conditions × timepoints]
RSA_diff_raw = squeeze(RSA_res(2,:,:,:,:)) - squeeze(RSA_res(1,:,:,:,:));
RSA_diff_raw = RSA_diff_raw(included,:,:,:);

% smooth across time
RSA_diff = zeros(size(RSA_diff_raw));
for i = 1:size(RSA_diff_raw,1) % subjects
    RSA_diff(i,:,:,:) = smoothRDM(squeeze(RSA_diff_raw(i,:,:,:)), ms_temporal_smoothing);
end

% convert distances (dissimilarity) to similarity
max_val = max(RSA_diff(:));          % maximum distance across subjects/conds/time
RSA_diff = 1 - (RSA_diff / max_val); % now higher = more similar


nSubjects = size(RSA_diff,1);
nConditions = size(RSA_diff,2);
nTimepoints = size(RSA_diff,4);
%% Load model RDMs
% set up model RDMs
four_state_prior_idx = 1:4;
six_state_prior_idx = 5:10;
four_state_trans_idx = 11:14;
six_state_trans_idx = 15:20;

meg_mk_RDMs

% Prepare design matrices
if ortho == 0
    design_mat = [within_factor_four_RDM(:) within_factor_six_RDM(:) ...
        factor_confusion_four_RDM(:) factor_confusion_six_RDM(:) squash(ones(nConditions))];
elseif ortho == 1
    design_mat = [within_factor_four_RDM(:) within_factor_six_RDM(:) squash(ones(nConditions))];
end

design_mat_conf = [factor_confusion_four_RDM(:) factor_confusion_six_RDM(:) squash(ones(nConditions))];

%% Compute correlations between data and model RDMs
rdm_corr = nan(nSubjects, size(design_mat,2), nTimepoints);

for i = 1:nSubjects
    for t = 1:nTimepoints
        data_tmp = reshape(squeeze(RSA_diff(i,:,:,t)), 1, []);
        
        % Optionally regress out factor confusion
        if ortho == 1
            beta_conf = pinv(design_mat_conf) * data_tmp';
            res = data_tmp' - design_mat_conf * beta_conf;
            data = res;
        else
            data = data_tmp;
        end
        
        for j = 1:size(design_mat,2)
            rdm_corr(i,j,t) = rankCorr_Kendall_taua(data, design_mat(:,j));
        end
    end
end

%% Permutation tests (cluster-based)
if run_perm_test == 1
    for k = 1:2
        data_cond_1_tmp = squeeze(rdm_corr(condition==1, k, :));
        data_cond_1 = permute(data_cond_1_tmp, [2,1]);

        data_cond_2_tmp = squeeze(rdm_corr(condition==2, k, :));
        data_cond_2 = permute(data_cond_2_tmp, [2,1]);

        if k == 1
            all_t_comp_4_factor_perms = permutation_distribution;
            all_t_comp_4_factor_sig = zeros(1, nTimepoints);
            all_t_comp_4_factor_sig(clusters{1,1}) = 1;
            data_cond_1_1 = data_cond_1; data_cond_2_1 = data_cond_2;
        else
            all_t_comp_6_factor_perms = permutation_distribution;
            all_t_comp_6_factor_sig = zeros(1, nTimepoints);
            all_t_comp_6_factor_sig(clusters{1,1}) = 1;
            data_cond_1_2 = data_cond_1; data_cond_2_2 = data_cond_2;
        end

        nan_subs = find(all(isnan(data_cond_2), 1));  % rows = subjects
        disp('Subjects with all NaNs in condition 2:')
        disp(nan_subs)

        % data_cond_1(:,nan_subs) = [];
        data_cond_2(:,nan_subs) = [];

        [clusters, p_values, t_sums, permutation_distribution] = ...
            permutest(data_cond_1, data_cond_2, dependent_samples, ...
                      p_threshold, num_permutations, two_sided, num_clusters);

    end

    % ANOVA for interaction
    data_cond_1_combined = cat(3, data_cond_1_1, data_cond_1_2);
    data_cond_2_combined = cat(3, data_cond_2_1, data_cond_2_2);    

    [anova_clusters, anova_p_values, F_vals, anova_permutation_distribution] = ...
        permutest_anova(data_cond_1_combined, data_cond_2_combined, ...
                        p_threshold, num_permutations, num_clusters, condition);

    all_F_sig = zeros(1, nTimepoints);
    all_F_sig(anova_clusters{1,1}) = 1;
    all_F_perms = anova_permutation_distribution;

    save('cluster_data_RSA_sensor_l2.mat', 'all_F_perms', 'all_F_sig', ...
         'all_t_comp_4_factor_perms', 'all_t_comp_4_factor_sig', ...
         'all_t_comp_6_factor_perms', 'all_t_comp_6_factor_sig');
else
    perm_data = load('cluster_data_RSA_sensor.mat');
    all_F_sig = perm_data.all_F_sig;
    all_t_comp_4_factor_sig = perm_data.all_t_comp_4_factor_sig;
    all_t_comp_6_factor_sig = perm_data.all_t_comp_6_factor_sig;
end


%% Compute means and SEM
rdm_corr_mn = nan(4, nTimepoints);
rdm_corr_sem = nan(4, nTimepoints);


% condition 1
rdm_corr_mn(1,:) = nanmean(rdm_corr(condition==1,1,:));
rdm_corr_mn(2,:) = nanmean(rdm_corr(condition==1,2,:));

% condition 2
rdm_corr_mn(3,:) = nanmean(rdm_corr(condition==2,1,:));
rdm_corr_mn(4,:) = nanmean(rdm_corr(condition==2,2,:));

% SEM
rdm_corr_sem(1,:) = nanstd(rdm_corr(condition==1,1,:)) ./ sqrt(sum(condition==1));
rdm_corr_sem(2,:) = nanstd(rdm_corr(condition==1,2,:)) ./ sqrt(sum(condition==1));
rdm_corr_sem(3,:) = nanstd(rdm_corr(condition==2,1,:)) ./ sqrt(sum(condition==2));
rdm_corr_sem(4,:) = nanstd(rdm_corr(condition==2,2,:)) ./ sqrt(sum(condition==2));


% Difference + SE
rdm_corr_diff = rdm_corr_mn(1:2,:) - rdm_corr_mn(3:4,:);
rdm_corr_diff_sem = sqrt( (rdm_corr_sem(1:2,:).^2 + rdm_corr_sem(3:4,:).^2) );



%% Plotting
cols.green = [0 186 85]/255; cols.gtrend = [80 120 90]/255; cols.k = [0 0 0]; cols.grey = [0.7843 0.7843 0.7843];

figure
g = tiledlayout(1,2, 'TileSpacing', 'loose', 'Padding', 'tight');

nexttile(g)
shadedErrorBar(1:nTimepoints, smooth(rdm_corr_mn(1,:),smoothing_fact_plots), ...
               smooth(rdm_corr_sem(1,:),smoothing_fact_plots), {'Color', cols.green}, 1); hold on
shadedErrorBar(1:nTimepoints, smooth(rdm_corr_mn(3,:),smoothing_fact_plots), ...
               smooth(rdm_corr_sem(3,:),smoothing_fact_plots), {'Color', cols.gtrend}, 1);
title('4-state graph factor')

nexttile(g)
shadedErrorBar(1:nTimepoints, smooth(rdm_corr_mn(2,:),smoothing_fact_plots), ...
               smooth(rdm_corr_sem(2,:),smoothing_fact_plots), {'Color', cols.grey}, 1); hold on
shadedErrorBar(1:nTimepoints, smooth(rdm_corr_mn(4,:),smoothing_fact_plots), ...
               smooth(rdm_corr_sem(4,:),smoothing_fact_plots), {'Color', cols.k}, 1);
title('6-state graph factor')

%% Plot difference (Fig 3D style)
%% Combined RSA plot with difference and clusters
cols.green = [0 186 85]/255; 
cols.gtrend = [80 120 90]/255; 
cols.k = [0 0 0]; 
cols.grey = [0.7843 0.7843 0.7843];

figure
g = tiledlayout(1,2, 'TileSpacing', 'loose', 'Padding', 'tight');

% --- 4-state graph factor ---
nexttile(g)
shadedErrorBar(1:nTimepoints, smooth(rdm_corr_mn(1,:), smoothing_fact_plots), ...
               smooth(rdm_corr_sem(1,:), smoothing_fact_plots), {'Color', cols.green}, 1); hold on
shadedErrorBar(1:nTimepoints, smooth(rdm_corr_mn(3,:), smoothing_fact_plots), ...
               smooth(rdm_corr_sem(3,:), smoothing_fact_plots), {'Color', cols.gtrend}, 1);

% Overlay t-test significance (optional)
sig_idx = find(all_t_comp_4_factor_sig==1);
if ~isempty(sig_idx)
    y_sig = max(rdm_corr_mn([1 3],:),[],1) + 0.02; % slightly above curves
    plot(sig_idx, y_sig(sig_idx), 's', 'MarkerSize', 8, 'MarkerEdgeColor', cols.k, 'MarkerFaceColor', cols.k)
end

title('4-state graph factor')
xlabel('Time (s)'); ylabel('Representational Similarity (\tau)')

% --- 6-state graph factor ---
nexttile(g)
shadedErrorBar(1:nTimepoints, smooth(rdm_corr_mn(2,:), smoothing_fact_plots), ...
               smooth(rdm_corr_sem(2,:), smoothing_fact_plots), {'Color', cols.grey}, 1); hold on
shadedErrorBar(1:nTimepoints, smooth(rdm_corr_mn(4,:), smoothing_fact_plots), ...
               smooth(rdm_corr_sem(4,:), smoothing_fact_plots), {'Color', cols.k}, 1);

% Overlay t-test significance (optional)
sig_idx2 = find(all_t_comp_6_factor_sig==1);
if ~isempty(sig_idx2)
    y_sig2 = max(rdm_corr_mn([2 4],:),[],1) + 0.02;
    plot(sig_idx2, y_sig2(sig_idx2), 's', 'MarkerSize', 8, 'MarkerEdgeColor', cols.k, 'MarkerFaceColor', cols.k)
end

title('6-state graph factor')
xlabel('Time (s)'); ylabel('Representational Similarity (\tau)')

%% --- Single-difference plot with Fig 3D styling ---
rdg = figure;
gg = tiledlayout(1,1,'TileSpacing','loose','Padding','tight');

nexttile(gg)

% Plot difference lines
h1 = shadedErrorBar(1:nTimepoints, smooth(rdm_corr_mn(1,:) - rdm_corr_mn(3,:),smoothing_fact_plots), ...
                    smooth(rdm_corr_diff_sem(1,:),smoothing_fact_plots), {'Color', cols.green}, 1); hold on;
h2 = shadedErrorBar(1:nTimepoints, smooth(rdm_corr_mn(2,:) - rdm_corr_mn(4,:),smoothing_fact_plots), ...
                    smooth(rdm_corr_diff_sem(2,:),smoothing_fact_plots), {'Color', cols.k}, 1); hold on;

% Axes limits and ticks
xlim([1 nTimepoints]);
xticks(1:10:nTimepoints);
xticklabels(linspace(-0.2,0.8,length(xticks)));
ylim(ylims_diff);
yticks(linspace(ylims_diff(1), ylims_diff(2), 5));

xtickangle(45);
set(gca, 'FontSize', 30, 'TickDir', 'out', 'color', 'w');
box off;

% Horizontal and vertical lines
yline(0, '-', 'LineWidth', 3);
xline(21, ':', 'LineWidth', 3);

% Make the shadedErrorBar lines thicker
set(findobj(gca, 'type', 'line'),'LineWidth',4);

% Overlay ANOVA cluster if present
if sum(all_F_sig==1) ~= 0
    firstIndex = find(all_F_sig == 1, 1, 'first');
    lastIndex = find(all_F_sig == 1, 1, 'last');
    line([firstIndex, lastIndex], [ylims_diff(2)-0.002, ylims_diff(2)-0.002], ...
         'Color', cols.gtrend, 'LineWidth', 12);
end

ylabel(gg, '\Delta Representational Similarity (\tau)', 'FontSize', 40);
xlabel(gg, 'Time relative to stimulus onset (s)', 'FontSize', 40);


fig = gcf;  % current figure handle

% Set desired size in pixels
exportWidth = 1200;
exportHeight = 800;
fig.Position(3) = exportWidth;
fig.Position(4) = exportHeight;

% Specify resolution in DPI
exportResolution = 300;

% Choose a filename
folder = '../plots';  % relative to current directory
if ~exist(folder, 'dir')
    mkdir(folder);   % create folder if it doesn't exist
end
% exportFileName = fullfile(folder, 'RSA_sensor_plot_L1.png');
exportFileName = fullfile(folder, 'RSA_sensor_plot_L2.png');

% Save as high-resolution PNG
print(fig, exportFileName, '-dpng', ['-r', num2str(exportResolution)]);

