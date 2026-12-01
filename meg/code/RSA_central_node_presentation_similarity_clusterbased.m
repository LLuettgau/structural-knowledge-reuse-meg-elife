%% RSA_central_node_presentation_similarity_clusterbased.m
%
% Second-level stats + plot for SIMILARITY timecourses from:
%   RSA_central_node_presentation_similarity.m
%
% SIMILARITY(subj, t) = mean L1 distance across 4 central-node
% cross-presentation pairs (prior 1st vs transfer 2nd, and vice versa,
% for Central A and Central B).
%
% Statistical comparison (cluster permutation):
%   Two-sample: even vs odd  (bridge prior vs line prior)
%
% Plot: difference timecourse (even - odd) with shadedErrorBar + sig row.

clear; close all; clc;

addpath(genpath(fullfile('..', 'MatFunc'))); % set relative to this script's folder

%% -------------------- cluster permutation params --------------------
run_perm_test      = 1;

p_form             = 0.10;    % cluster-forming threshold
alpha_cluster      = 0.05;    % corrected cluster-level alpha
num_permutations   = 1000;
two_sided          = false;
num_clusters       = Inf;

dependent_samples_twosamp = 0;

base_path = '../';

%% ===================== SUBJECT INCLUSION =====================
meg_SpecifySubjects   % provides sub_list (cell array of SIDs)

load(fullfile(base_path,'data','is.mat'),'is');

% normalise requested IDs
sub_list = sub_list(:);
for i = 1:numel(sub_list)
    if iscell(sub_list{i}),   sub_list{i} = sub_list{i}{1};   end
    if isstring(sub_list{i}), sub_list{i} = char(sub_list{i}); end
    sub_list{i} = strtrim(sub_list{i});
end

%% ===================== LOAD SIMILARITY =====================
S = load(fullfile(base_path,'data','RSA', ...
    'rsa_central_node_presentation_similarity_L1_timecourses.mat'));

SIMILARITY_full = S.SIMILARITY_out;   % nFileSubs x time
nT              = size(SIMILARITY_full, 2);

% Recover subject IDs in file row order via subj_idx -> is.fnSID
file_sids = is.fnSID(S.subj_idx(:));
file_sids = cellfun(@(x) strtrim(char(x)), file_sids, 'UniformOutput', false);

%% ===================== MAP sub_list -> file rows =====================
[tf, keep_idx] = ismember(sub_list, file_sids);

if ~all(tf)
    missing = sub_list(~tf);
    fprintf('Missing %d requested subjects in SIMILARITY file:\n', sum(~tf));
    disp(missing(:)');
    error('Some requested subjects not present in SIMILARITY file.');
end

fprintf('Keeping %d/%d requested subjects.\n', numel(sub_list), numel(sub_list));

data_to_plot   = SIMILARITY_full(keep_idx, :);   % nKeep x time
sub_list_clean = sub_list;
nKeep          = numel(sub_list_clean);

fprintf('data_to_plot size = [%d x %d]\n', size(data_to_plot,1), size(data_to_plot,2));

%% ===================== ODD / EVEN GROUPS =====================
subnum = nan(nKeep, 1);
for k = 1:nKeep
    m = regexp(sub_list_clean{k}, '\d+', 'match');
    if isempty(m), error('Could not parse numeric subject id from "%s"', sub_list_clean{k}); end
    subnum(k) = str2double(m{end});
end

odd_mask  = mod(subnum, 2) == 1;
even_mask = mod(subnum, 2) == 0;

n_odd  = sum(odd_mask);
n_even = sum(even_mask);

fprintf('Odd  (line prior):   n=%d\n', n_odd);
fprintf('Even (bridge prior): n=%d\n', n_even);

%% ===================== PREP DATA (time x subjects) =====================
odd_data  = permute(data_to_plot(odd_mask,  :), [2 1]);   % time x subj
even_data = permute(data_to_plot(even_mask, :), [2 1]);

% remove all-NaN subjects from full-timecourse versions (used below)
odd_data(:,  all(isnan(odd_data),  1)) = [];
even_data(:, all(isnan(even_data), 1)) = [];

%% ===================== BASELINE CORRECTION (per subject) =====================
% Timepoints 1:25 = pre-stimulus (-250 to 0 ms); stimulus onset at tp 26
baseline_tp = 1:25;
baseline    = nanmean(data_to_plot(:, baseline_tp), 2);   % nKeep x 1
data_bc     = data_to_plot - baseline;                    % subtract per subject

%% ===================== RESTRICT TO POST-STIMULUS =====================
% Keep only timepoints from stimulus onset (tp 26) onwards
post_tp  = 26:nT;
data_post = data_bc(:, post_tp);   % nKeep x nPost
nT_post  = numel(post_tp);

fprintf('Post-stimulus timepoints: %d (tp 26 to %d)\n', nT_post, nT);

%% ===================== TWO-SAMPLE PERMUTATION TEST =====================
% On baseline-corrected, post-stimulus data
odd_data_post  = permute(data_post(odd_mask,  :), [2 1]);   % nT_post x subj
even_data_post = permute(data_post(even_mask, :), [2 1]);

odd_data_post(:,  all(isnan(odd_data_post),  1)) = [];
even_data_post(:, all(isnan(even_data_post), 1)) = [];

fprintf('Odd  perm data: time=%d, subj=%d\n', size(odd_data_post,1), size(odd_data_post,2));
fprintf('Even perm data: time=%d, subj=%d\n', size(even_data_post,1), size(even_data_post,2));

sig_twosamp_cluster = zeros(1, nT_post);

if run_perm_test

    [tw_clusters, tw_pvals, tw_tsums, tw_perm_dist] = permutest( ...
        even_data_post, odd_data_post, dependent_samples_twosamp, ...
        p_form, num_permutations, two_sided, num_clusters);

    sig_twosamp_cluster = pvals_to_sigmask(tw_clusters, tw_pvals, nT_post, alpha_cluster);

    save(fullfile(base_path,'data','RSA','perm_central_node_presentation_similarity.mat'), ...
        'tw_clusters','tw_pvals','tw_tsums','tw_perm_dist', ...
        'p_form','alpha_cluster','num_permutations','two_sided','num_clusters');

    fprintf('Two-sample: %d significant clusters (alpha=%.3f)\n', sum(tw_pvals < alpha_cluster), alpha_cluster);
end

%% ===================== UNCORRECTED two-sample t (descriptive) =====================
t_twosamp_unc = nan(1, nT_post);
p_twosamp_unc = nan(1, nT_post);

for t = 1:nT_post
    v_odd  = data_post(odd_mask,  t);
    v_even = data_post(even_mask, t);
    v_odd  = v_odd(isfinite(v_odd));
    v_even = v_even(isfinite(v_even));
    if numel(v_odd) >= 3 && numel(v_even) >= 3
        [~, p, ~, stats]  = ttest2(v_even, v_odd);
        t_twosamp_unc(t)  = stats.tstat;
        p_twosamp_unc(t)  = p;
    end
end



%% ===================== DIFFERENCE TIMECOURSE (even - odd) =====================
mn_odd  = nanmean(data_post(odd_mask,  :), 1);
mn_even = nanmean(data_post(even_mask, :), 1);

diff_mn = mn_even - mn_odd;

% SEM of the difference: sqrt(sem_even^2 + sem_odd^2)
sem_odd  = nanstd(data_post(odd_mask,  :), [], 1) ./ sqrt(n_odd);
sem_even = nanstd(data_post(even_mask, :), [], 1) ./ sqrt(n_even);
sem_diff = sqrt(sem_odd.^2 + sem_even.^2);

%% ===================== PLOT =====================
cols.sig    = [0 0 0]/255;   % dark green for sig bar

smoothing_fact_plots = 5;

% Set ylims based on data range — adjust if needed
ylims = [min(smooth(diff_mn - sem_diff, smoothing_fact_plots)) * 1.3, ...
         max(smooth(diff_mn + sem_diff, smoothing_fact_plots)) * 1.3];
ylims = [-0.1 0.1];   % fallback symmetric; remove this line to use data-driven limits

h = figure('Color','w');

shadedErrorBar(1:nT_post, smooth(diff_mn, smoothing_fact_plots), smooth(sem_diff, smoothing_fact_plots), ...
        {'-k', 'LineWidth', 2}, 1);
hold on;

% significance bar (two-sample cluster)
y_sig = ylims(2) - 0.02 * range(ylims);
plot_sig_runs(sig_twosamp_cluster, y_sig, cols.sig, 8);

xlim([1 nT_post]); ylim(ylims);


% x-axis: 0 to end of post-stimulus window (tp 26 = 0 ms, each tp = 8.33 ms)
nTicks   = min(11, nT_post);

orig_ticks = linspace(1, 151, 13);          % original tick positions
post_ticks = orig_ticks(orig_ticks >= 26);  % keep only post-stimulus ones
xticks(post_ticks - 25);                    % shift to post-stimulus index space
xticklabels(0:0.125:1.25);


yticks(linspace(ylims(1), ylims(2), 5));
ytickformat('%.3f');
ax = gca;
ax.YAxis.Exponent = 0;


set(gca, 'TickDir','out','Box','off','FontSize',30,'FontWeight','normal','color','w', ...
    'XColor','k','YColor','k');
set(findobj(gca,'type','line'),'linew', 4);

yline(0, '-', 'LineWidth', 3, 'Color', 'k');

xlabel('Time relative to stimulus onset (sec)', 'FontSize', 40);
ylabel({'Similarity difference'}, 'FontSize', 40);

% ---- save ----
plot_dir = fullfile(base_path, 'plots');
if ~exist(plot_dir,'dir'), mkdir(plot_dir); end

exportFileName = fullfile(plot_dir, 'RSA_central_node_presentation_similarity_diff.png');
fig = h;
fig.Position(3) = 1600;
fig.Position(4) = 800;
print(fig, exportFileName, '-dpng', '-r600');
fprintf('Saved: %s\n', exportFileName);


%% ========================================================================
%% HELPERS
%% ========================================================================

function sig = pvals_to_sigmask(clusters, pvals, nT, alpha_cluster)
    sig = zeros(1, nT);
    if isempty(clusters) || isempty(pvals), return; end
    pvals = pvals(:);
    nC = min(numel(clusters), numel(pvals));
    for c = 1:nC
        if pvals(c) < alpha_cluster && ~isempty(clusters{c})
            idx = clusters{c}(:)';
            idx = idx(isfinite(idx) & idx >= 1 & idx <= nT);
            sig(idx) = 1;
        end
    end
end

function plot_sig_runs(sigVec, y, col, lw)
    sigVec = sigVec(:)' > 0;
    if ~any(sigVec), return; end
    d      = diff([0 sigVec 0]);
    starts = find(d ==  1);
    ends   = find(d == -1) - 1;
    for k = 1:numel(starts)
        plot(starts(k):ends(k), y * ones(1, ends(k)-starts(k)+1), ...
            '-', 'Color', col, 'LineWidth', lw);
    end
end