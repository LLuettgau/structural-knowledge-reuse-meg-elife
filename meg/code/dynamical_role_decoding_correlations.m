%% ========================================================================
% Figure-style brain-behavior correlations + permutation test (Spearman)
%   Y: 6-graph factor MEG decoding strength (mean accuracy over dec_tp)
%   X: transfer learning performance (experienced probes: exp_res; inference: inf_res)
%      - 4-graph transfer: col 6
%      - 6-graph transfer: col 7
%
% Layout: 2 rows x 4 cols (SI figure) + separate 4-panel Fig5 C+D
%   Row 1: X = 6-graph transfer
%   Row 2: X = 4-graph transfer
%   Cols:  Experience (4-cycle prior | 6-bridge prior), Inference (4-cycle prior | 6-bridge prior)
%
% Permutation test: shuffle Y relative to X within panel, compute p_perm (two-tailed)
%
% OPTION B REFACTOR: rho/p for each unique (x,y) pair is computed ONCE and
% cached, then passed into BOTH the Fig5 C+D figure and the SI 2x5 figure.
% This guarantees identical rho/p for shared panels across both figures,
% rather than each figure re-running its own independent permutation draw.
% ========================================================================

clc; clear;

rng(42);   % single seed for the whole script -> reproducible across reruns

base_path = '../';
addpath([base_path '/functions'])
addpath([base_path '/data/Dynamical_role_decoding/'])
addpath(genpath([base_path '/MatFunc/']))

%% -------------------- decoding participant IDs (fixed order; length 50) --------------------
participants = {
    '501' '502' '504' '505' '506'...
    '507' '508' '509' '511' '512'...
    '513' '514' '515' '517' '516'...
    '518' '521' '519' '525' '522'...
    '520' '526' '529' '530' '532'...
    '534' '535' '531' '538' '533'...
    '536' '540' '537' '542' '539'...
    '544' '543' '546' '545' '548'...
    '550' '547' '552' '554' '549'...
    '551' '555' '557' '559' '562' };
participants = participants(:);
subj_id_dec = cellfun(@str2double, participants);

odd_mask  = mod(subj_id_dec,2)==1;   % 4-cycle prior (green)
even_mask = ~odd_mask;               % 6-bridge prior (black)

%% -------------------- load decoding accuracies --------------------
S = load([base_path '/data/Dynamical_role_decoding/meg_decoding_results.mat'], ...
         'accuracy_group1','accuracy_group2');

accuracy_group1 = S.accuracy_group1;   % 25 x time (ODD)
accuracy_group2 = S.accuracy_group2;   % 25 x time (EVEN)

nTime = size(accuracy_group1,2);
if size(accuracy_group2,2) ~= nTime
    error('accuracy_group1 and accuracy_group2 have different nTime.');
end

% timepoints showing group difference in decoding
dec_tp = [37 38 39 40 41 54 55 56 57 58];
if any(dec_tp < 1) || any(dec_tp > nTime)
    error('dec_tp contains indices outside [1..%d].', nTime);
end

% per-subject MEG decoding strength
meg_strength_odd  = mean(accuracy_group1(:, dec_tp), 2); % 25x1
meg_strength_even = mean(accuracy_group2(:, dec_tp), 2); % 25x1

%% -------------------- load behavior tables --------------------
B = load([base_path '/data/all_behav_data_MEG.mat'], 'exp_res','inf_res');
exp_res = B.exp_res;   % experienced probes (transfer phase)
inf_res = B.inf_res;   % inference probes (transfer phase)

if ~isnumeric(exp_res) || ~isnumeric(inf_res)
    error('exp_res and inf_res must be numeric matrices.');
end

% align behavior rows to decoding participant IDs using column 1 (subject ID)
subj_id_beh = exp_res(:,1);
[tf, loc] = ismember(subj_id_dec, subj_id_beh);
if any(~tf)
    error('Some decoding participants missing in behavior data: %s', mat2str(subj_id_dec(~tf)'));
end

exp_res = exp_res(loc,:);
inf_res = inf_res(loc,:);

% Transfer learning columns
col_transfer4 = 6;
col_transfer6 = 7;

x_exp_4 = exp_res(:, col_transfer4);
x_exp_6 = exp_res(:, col_transfer6);

x_inf_4 = inf_res(:, col_transfer4);
x_inf_6 = inf_res(:, col_transfer6);

%% -------------------- split X by group (odd/even) --------------------
% ODD (4-cycle prior)
x_exp_4_odd = x_exp_4(odd_mask);
x_exp_6_odd = x_exp_6(odd_mask);
x_inf_4_odd = x_inf_4(odd_mask);
x_inf_6_odd = x_inf_6(odd_mask);

% EVEN (6-bridge prior)
x_exp_4_even = x_exp_4(even_mask);
x_exp_6_even = x_exp_6(even_mask);
x_inf_4_even = x_inf_4(even_mask);
x_inf_6_even = x_inf_6(even_mask);

%% -------------------- plotting settings --------------------
green = [0 186 85]/255;
black = [0 0 0];

ylims = [0.30 0.38];
xlims = [0.20 1.00];

nperm = 10000;         % permutation count
corr_type = 'Spearman';

col_titles = {'4-Cycle Prior', '6-Bridge Prior', '4-Cycle Prior', '6-Bridge Prior'};
section_titles = {'Experience Probes', 'Inference Probes'};

%% -------------------- Option B: compute rho/p ONCE per unique panel --------------------
% Row 1 (6-graph transfer) -- shared between Fig5 C+D and SI figure Row 1
[rho_exp6_odd,  p_exp6_odd ] = deal_rho_p(x_exp_6_odd,  meg_strength_odd,  corr_type, nperm);
[rho_exp6_even, p_exp6_even] = deal_rho_p(x_exp_6_even, meg_strength_even, corr_type, nperm);
[rho_inf6_odd,  p_inf6_odd ] = deal_rho_p(x_inf_6_odd,  meg_strength_odd,  corr_type, nperm);
[rho_inf6_even, p_inf6_even] = deal_rho_p(x_inf_6_even, meg_strength_even, corr_type, nperm);

% Row 2 (4-graph transfer) -- only appears in SI figure
[rho_exp4_odd,  p_exp4_odd ] = deal_rho_p(x_exp_4_odd,  meg_strength_odd,  corr_type, nperm);
[rho_exp4_even, p_exp4_even] = deal_rho_p(x_exp_4_even, meg_strength_even, corr_type, nperm);
[rho_inf4_odd,  p_inf4_odd ] = deal_rho_p(x_inf_4_odd,  meg_strength_odd,  corr_type, nperm);
[rho_inf4_even, p_inf4_even] = deal_rho_p(x_inf_4_even, meg_strength_even, corr_type, nperm);

%% -------------------- Fig5 Panels C+D (separate figure) --------------------
plot_panels_CD(x_exp_6_odd, x_exp_6_even, x_inf_6_odd, x_inf_6_even, ...
    meg_strength_odd, meg_strength_even, ...
    green, black, xlims, ylims, base_path, ...
    rho_exp6_odd, p_exp6_odd, rho_exp6_even, p_exp6_even, ...
    rho_inf6_odd, p_inf6_odd, rho_inf6_even, p_inf6_even);

%% -------------------- build figure (Option A: left label tile) --------------------
fig = figure('Color','w');

% Make a 2x4 layout now (no more left label-tile column, since labels move right)
t = tiledlayout(2,4,'TileSpacing','compact','Padding','compact');

% Reserve bottom ~10% of the figure for the x-label by shrinking the tiledlayout itself
t.OuterPosition = [0 0.10 1 0.88];

%% -------------------- Row 1: X = 6-graph transfer --------------------
nexttile(t,1);
local_scatter_panel(x_exp_6_odd, meg_strength_odd, green, xlims, ylims, rho_exp6_odd, p_exp6_odd);
title(col_titles{1}, 'FontWeight','bold','Color','k');

nexttile(t,2);
local_scatter_panel(x_exp_6_even, meg_strength_even, black, xlims, ylims, rho_exp6_even, p_exp6_even);
title(col_titles{2}, 'FontWeight','bold','Color','k');

nexttile(t,3);
local_scatter_panel(x_inf_6_odd, meg_strength_odd, green, xlims, ylims, rho_inf6_odd, p_inf6_odd);
title(col_titles{3}, 'FontWeight','bold','Color','k');

ax_row1_right = nexttile(t,4);
local_scatter_panel(x_inf_6_even, meg_strength_even, black, xlims, ylims, rho_inf6_even, p_inf6_even);
title(col_titles{4}, 'FontWeight','bold','Color','k');

%% -------------------- Row 2: X = 4-graph transfer --------------------
nexttile(t,5);
local_scatter_panel(x_exp_4_odd, meg_strength_odd, green, xlims, ylims, rho_exp4_odd, p_exp4_odd);

nexttile(t,6);
local_scatter_panel(x_exp_4_even, meg_strength_even, black, xlims, ylims, rho_exp4_even, p_exp4_even);

nexttile(t,7);
local_scatter_panel(x_inf_4_odd, meg_strength_odd, green, xlims, ylims, rho_inf4_odd, p_inf4_odd);

ax_row2_right = nexttile(t,8);
local_scatter_panel(x_inf_4_even, meg_strength_even, black, xlims, ylims, rho_inf4_even, p_inf4_even);

%% -------------------- Shared labels + styling --------------------
ylabel(t,'');

axLbl = axes(fig, 'Position',[0 0 1 1], 'Visible','off');
axLbl.Clipping = 'off';

text(axLbl, 0.50, 0.03, 'Behavioral Accuracy', ...
    'Units','normalized', ...
    'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom', ...
    'FontSize',14, ...
    'FontWeight','normal', ...
    'Color','k');

text(axLbl, 0.005, 0.50, 'Average Classification Accuracy', ...
    'Units','normalized', ...
    'Rotation',90, ...
    'HorizontalAlignment','center', ...
    'VerticalAlignment','middle', ...
    'FontSize',14, ...
    'FontWeight','normal', ...
    'Color','k');

% Force white background + black axes/ticks/labels on every real panel
ax = findall(fig,'Type','axes');
ax = ax(ax ~= axLbl);
set(ax, 'Box','off', 'TickDir','out', 'FontSize', 11, ...
    'Color','w', 'XColor','k', 'YColor','k');
for k = 1:numel(ax)
    ax(k).YAxis.Exponent = 0;
end

%% -------------------- Row labels, now on the RIGHT of the rightmost column --------------------
% Get the rightmost column's position to anchor the labels just outside it
pos_row1_right = ax_row1_right.Position;  % [left bottom width height]
pos_row2_right = ax_row2_right.Position;

right_edge_row1 = pos_row1_right(1) + pos_row1_right(3);
right_edge_row2 = pos_row2_right(1) + pos_row2_right(3);

label_x_offset = 0.015;  % distance from the rightmost panel's right edge

text(axLbl, right_edge_row1 + label_x_offset, pos_row1_right(2) + pos_row1_right(4)/2, ...
    '6-bridge graph', ...
    'Units','normalized', ...
    'Rotation',-90, ...
    'HorizontalAlignment','center', ...
    'VerticalAlignment','middle', ...
    'FontSize',12, ...
    'FontWeight','bold', ...
    'Color','k');

text(axLbl, right_edge_row2 + label_x_offset, pos_row2_right(2) + pos_row2_right(4)/2, ...
    '4-cycle graph', ...
    'Units','normalized', ...
    'Rotation',-90, ...
    'HorizontalAlignment','center', ...
    'VerticalAlignment','middle', ...
    'FontSize',12, ...
    'FontWeight','bold', ...
    'Color','k');


%% -------------------- Steiger test: MEG vs 4-graph vs 6-graph (EVEN group, experience) --------------------
exp4 = exp_res(:,6);   % 4-graph transfer (experienced)
exp6 = exp_res(:,7);   % 6-graph transfer (experienced)

X = meg_strength_even;      % MEG decoding strength
Y = exp4(even_mask);        % 4-graph transfer (experienced)
Z = exp6(even_mask);        % 6-graph transfer (experienced)

ok = isfinite(X) & isfinite(Y) & isfinite(Z);
X = X(ok); Y = Y(ok); Z = Z(ok);
n = numel(X);

r_meg_4 = corr(X, Y, 'type','Spearman');
r_meg_6 = corr(X, Z, 'type','Spearman');
r_4_6   = corr(Y, Z, 'type','Spearman');

[tval, pval] = steiger_dep_corr(r_meg_4, r_meg_6, r_4_6, n);

fprintf('\nEVEN group - experienced transfer:\n');
fprintf('  r(MEG, 4-graph) = %.3f\n', r_meg_4);
fprintf('  r(MEG, 6-graph) = %.3f\n', r_meg_6);
fprintf('  r(4-graph, 6-graph) = %.3f\n', r_4_6);
fprintf('  Steiger test: t = %.3f, p = %.4g\n', tval, pval);

%% -------------------- Independent-samples correlation comparison (Fisher r-to-z) --------------------
% Re-use the SAME cached rho/n values computed above (Option B) instead of
% recomputing rho separately here -- guarantees consistency with the figures.

n_odd_exp  = sum(isfinite(x_exp_6_odd)  & isfinite(meg_strength_odd));
n_even_exp = sum(isfinite(x_exp_6_even) & isfinite(meg_strength_even));
[Z_exp, p_diff_exp] = fisher_z_independent(rho_exp6_even, n_even_exp, rho_exp6_odd, n_odd_exp);

fprintf('\nExperience probes (6-bridge transfer):\n');
fprintf('  4-cycle prior:  rho = %.2f, p = %.3f (n=%d)\n', rho_exp6_odd,  p_exp6_odd,  n_odd_exp);
fprintf('  6-bridge prior: rho = %.2f, p = %.3f (n=%d)\n', rho_exp6_even, p_exp6_even, n_even_exp);
fprintf('  Fisher r-to-z:  Z = %.2f, p = %.3f\n', Z_exp, p_diff_exp);

n_odd_inf  = sum(isfinite(x_inf_6_odd)  & isfinite(meg_strength_odd));
n_even_inf = sum(isfinite(x_inf_6_even) & isfinite(meg_strength_even));
[Z_inf, p_diff_inf] = fisher_z_independent(rho_inf6_even, n_even_inf, rho_inf6_odd, n_odd_inf);

fprintf('\nInference probes (6-bridge transfer):\n');
fprintf('  4-cycle prior:  rho = %.2f, p = %.3f (n=%d)\n', rho_inf6_odd,  p_inf6_odd,  n_odd_inf);
fprintf('  6-bridge prior: rho = %.2f, p = %.3f (n=%d)\n', rho_inf6_even, p_inf6_even, n_even_inf);
fprintf('  Fisher r-to-z:  Z = %.2f, p = %.3f\n', Z_inf, p_diff_inf);



%% -------------------- 4-cycle and 6-bridge transfer accuracy, per prior group --------------------
% Tests whether accuracy on the two graph components during transfer learning
% are correlated -- a general-ability account predicts a positive correlation
% regardless of prior group; absence of such a correlation would weaken that account.

% Using experience probes (x_exp_4_*, x_exp_6_*) -- adjust to inf_res variants
% if the co-author meant inference probes instead.

[rho_beh_odd,  p_beh_odd ] = deal_rho_p(x_exp_4_odd,  x_exp_6_odd,  corr_type, nperm);
[rho_beh_even, p_beh_even] = deal_rho_p(x_exp_4_even, x_exp_6_even, corr_type, nperm);

n_beh_odd  = sum(isfinite(x_exp_4_odd)  & isfinite(x_exp_6_odd));
n_beh_even = sum(isfinite(x_exp_4_even) & isfinite(x_exp_6_even));

[Z_beh, p_diff_beh] = fisher_z_independent(rho_beh_even, n_beh_even, rho_beh_odd, n_beh_odd);

fprintf('\n=== Behavioral correlation: 4-cycle vs 6-bridge transfer accuracy (experience probes) ===\n');
fprintf('  4-cycle prior group:  rho = %.2f, p = %.3f (n=%d)\n', rho_beh_odd,  p_beh_odd,  n_beh_odd);
fprintf('  6-bridge prior group: rho = %.2f, p = %.3f (n=%d)\n', rho_beh_even, p_beh_even, n_beh_even);
fprintf('  Fisher r-to-z (group comparison): Z = %.2f, p = %.3f\n', Z_beh, p_diff_beh);


% Inference probes version
[rho_beh_inf_odd,  p_beh_inf_odd ] = deal_rho_p(x_inf_4_odd,  x_inf_6_odd,  corr_type, nperm);
[rho_beh_inf_even, p_beh_inf_even] = deal_rho_p(x_inf_4_even, x_inf_6_even, corr_type, nperm);

n_beh_inf_odd  = sum(isfinite(x_inf_4_odd)  & isfinite(x_inf_6_odd));
n_beh_inf_even = sum(isfinite(x_inf_4_even) & isfinite(x_inf_6_even));

[Z_beh_inf, p_diff_beh_inf] = fisher_z_independent(rho_beh_inf_even, n_beh_inf_even, rho_beh_inf_odd, n_beh_inf_odd);

fprintf('\n=== Behavioral correlation: 4-cycle vs 6-bridge transfer accuracy (inference probes) ===\n');
fprintf('  4-cycle prior group:  rho = %.2f, p = %.3f (n=%d)\n', rho_beh_inf_odd,  p_beh_inf_odd,  n_beh_inf_odd);
fprintf('  6-bridge prior group: rho = %.2f, p = %.3f (n=%d)\n', rho_beh_inf_even, p_beh_inf_even, n_beh_inf_even);
fprintf('  Fisher r-to-z (group comparison): Z = %.2f, p = %.3f\n', Z_beh_inf, p_diff_beh_inf);


%% -------------------- Decoding accuracy summary stats --------------------
mean_odd_overall  = mean(accuracy_group1(:), 'omitnan');
mean_even_overall = mean(accuracy_group2(:), 'omitnan');

sd_odd_overall  = std(mean(accuracy_group1, 2, 'omitnan'), 'omitnan');
sd_even_overall = std(mean(accuracy_group2, 2, 'omitnan'), 'omitnan');

n_odd  = size(accuracy_group1, 1);
n_even = size(accuracy_group2, 1);

sem_odd_overall  = sd_odd_overall  / sqrt(n_odd);
sem_even_overall = sd_even_overall / sqrt(n_even);

fprintf('\n=== Decoding accuracy: full time-course average ===\n');
fprintf('  4-cycle prior (odd,  n=%d): mean = %.4f, SD = %.4f, SEM = %.4f\n', ...
    n_odd, mean_odd_overall, sd_odd_overall, sem_odd_overall);
fprintf('  6-bridge prior (even, n=%d): mean = %.4f, SD = %.4f, SEM = %.4f\n', ...
    n_even, mean_even_overall, sd_even_overall, sem_even_overall);

mean_odd_sig  = mean(meg_strength_odd,  'omitnan');
mean_even_sig = mean(meg_strength_even, 'omitnan');

sd_odd_sig  = std(meg_strength_odd,  'omitnan');
sd_even_sig = std(meg_strength_even, 'omitnan');

sem_odd_sig  = sd_odd_sig  / sqrt(numel(meg_strength_odd));
sem_even_sig = sd_even_sig / sqrt(numel(meg_strength_even));

fprintf('\n=== Decoding accuracy: significant timepoints only (dec_tp) ===\n');
fprintf('  4-cycle prior (odd,  n=%d): mean = %.4f, SD = %.4f, SEM = %.4f\n', ...
    numel(meg_strength_odd), mean_odd_sig, sd_odd_sig, sem_odd_sig);
fprintf('  6-bridge prior (even, n=%d): mean = %.4f, SD = %.4f, SEM = %.4f\n', ...
    numel(meg_strength_even), mean_even_sig, sd_even_sig, sem_even_sig);

[~, p_ttest, ~, stats_ttest] = ttest2_safe(meg_strength_odd, meg_strength_even);
fprintf('\n  Independent t-test (sig. window): t(%d) = %.2f, p = %.4g\n', ...
    stats_ttest.df, stats_ttest.tstat, p_ttest);

%% -------------------- save SI figure --------------------
fig.Units = 'inches';
fig.Position(3) = 12;   % width  (try 11-14)
fig.Position(4) = 6;    % height (keep aspect reasonable)

outname = [base_path '/plots/meg_decoder_brain_behavior_corr_perm.png'];
print(fig, outname, '-dpng', '-r600');

fprintf('Saved: %s\n', outname);

%% ========================================================================
% Local helper functions
% ========================================================================

function [rho, pperm] = deal_rho_p(x, y, corr_type, nperm)
% Computes Spearman rho and a permutation-based two-tailed p-value ONCE.
% This is the single source of truth reused by both Fig5 C+D and the SI figure.

x = x(:); y = y(:);
ok = isfinite(x) & isfinite(y);
x = x(ok); y = y(ok);

rho = NaN; pperm = NaN;
if numel(x) >= 5
    rho = corr(x, y, 'type', corr_type);

    n = numel(y);
    perm_r = nan(nperm,1);
    for i = 1:nperm
        yp = y(randperm(n));
        perm_r(i) = corr(x, yp, 'type', corr_type);
    end
    pperm = mean(abs(perm_r) >= abs(rho));
end
end


function local_scatter_panel(x, y, col, xlims, ylims, rho, pperm)
% scatter + least-squares trend line, using a PRECOMPUTED rho/p
% (no longer runs its own permutation test internally -- see deal_rho_p)

x = x(:); y = y(:);
ok = isfinite(x) & isfinite(y);
x = x(ok); y = y(ok);

scatter(x, y, 75, 'filled', 'MarkerFaceColor', col, 'MarkerEdgeColor', 'none');
hold on;

if numel(x) >= 2
    p = polyfit(x, y, 1);
    xx = linspace(xlims(1), xlims(2), 100);
    yy = polyval(p, xx);
    plot(xx, yy, '-', 'Color', col, 'LineWidth', 3);
end

xlim(xlims); ylim(ylims);
xticks([0.2 0.4 0.6 0.8 1.0]);
yticks(linspace(ylims(1), ylims(2), 5));
ytickformat('%.2f');

% rho/p text, bottom-right
txt = sprintf('rho = %.2f\np = %.3f', rho, pperm);
text(xlims(2) - 0.03*range(xlims), ylims(1) + 0.04*range(ylims), txt, ...
    'FontSize', 12, 'Color', [0 0 0], ...
    'HorizontalAlignment', 'right', ...
    'VerticalAlignment', 'bottom');

end

function [tval, pval] = steiger_dep_corr(r12, r13, r23, n)
% Steiger (1980) test for comparing two dependent correlations
% r12 = corr(X,Y), r13 = corr(X,Z), r23 = corr(Y,Z), n = sample size
% H0: r12 == r13

num = (r12 - r13) * sqrt((n - 1) * (1 + r23));
den = sqrt(2 * (n - 1) / (n - 3) * ...
      (1 - r12^2 - r13^2 - r23^2 + 2*r12*r13*r23));

tval = num / den;
pval = 2 * (1 - tcdf(abs(tval), n - 3));
end


function [Z, p] = fisher_z_independent(r1, n1, r2, n2)
% Fisher r-to-z test comparing two correlations from independent samples
% H0: r1 == r2 (population correlations equal)

z1 = atanh(r1);
z2 = atanh(r2);
se_diff = sqrt(1/(n1 - 3) + 1/(n2 - 3));

Z = (z1 - z2) / se_diff;
p = 2 * (1 - normcdf(abs(Z)));   % two-tailed
end


function [h, p, ci, stats] = ttest2_safe(x, y)
[h, p, ci, stats] = ttest2(x, y);
end


function plot_panels_CD(x_exp_odd, x_exp_even, x_inf_odd, x_inf_even, ...
                         y_odd, y_even, col_odd, col_even, xlims, ylims, base_path, ...
                         rho_exp_odd, p_exp_odd, rho_exp_even, p_exp_even, ...
                         rho_inf_odd, p_inf_odd, rho_inf_even, p_inf_even)
% Builds the 4-panel Fig5 C+D brain-behavior correlation grid
% (Experience probes | Inference probes) x (4-Cycle Prior | 6-Bridge Prior)
% Manual axes positioning (no tiledlayout) to allow custom gaps between panels.
% Uses PRECOMPUTED rho/p (Option B) so values match the SI figure exactly.

fig2 = figure('Color','w');

% ---- manual panel positions [left bottom width height], normalized ----
panel_w = 0.19;
panel_h = 0.72;
panel_bottom = 0.18;

gap_small = 0.045;  % gap between panels 1-2 and panels 3-4
gap_large = 0.08;   % gap between panel 2 and panel 3

left_margin = 0.07;

x1 = left_margin;
x2 = x1 + panel_w + gap_small;
x3 = x2 + panel_w + gap_large;
x4 = x3 + panel_w + gap_small;

positions = {
    [x1 panel_bottom panel_w panel_h], ...
    [x2 panel_bottom panel_w panel_h], ...
    [x3 panel_bottom panel_w panel_h], ...
    [x4 panel_bottom panel_w panel_h]
};

col_titles = {'4-Cycle Prior', '6-Bridge Prior', '4-Cycle Prior', '6-Bridge Prior'};

% ---- panel 1: Experience, 4-cycle prior ----
ax1 = axes(fig2,'Position',positions{1});
axes(ax1); %#ok<LAXES>
local_scatter_panel(x_exp_odd, y_odd, col_odd, xlims, ylims, rho_exp_odd, p_exp_odd);
title(col_titles{1}, 'FontWeight','bold','Color','k');

% ---- panel 2: Experience, 6-bridge prior ----
ax2 = axes(fig2,'Position',positions{2});
axes(ax2); %#ok<LAXES>
local_scatter_panel(x_exp_even, y_even, col_even, xlims, ylims, rho_exp_even, p_exp_even);
title(col_titles{2}, 'FontWeight','bold','Color','k');

% ---- panel 3: Inference, 4-cycle prior ----
ax3 = axes(fig2,'Position',positions{3});
axes(ax3); %#ok<LAXES>
local_scatter_panel(x_inf_odd, y_odd, col_odd, xlims, ylims, rho_inf_odd, p_inf_odd);
title(col_titles{3}, 'FontWeight','bold','Color','k');

% ---- panel 4: Inference, 6-bridge prior ----
ax4 = axes(fig2,'Position',positions{4});
axes(ax4); %#ok<LAXES>
local_scatter_panel(x_inf_even, y_even, col_even, xlims, ylims, rho_inf_even, p_inf_even);
title(col_titles{4}, 'FontWeight','bold','Color','k');

all_axes = [ax1 ax2 ax3 ax4];

% Shared x/y labels via a single invisible full-figure axes
lbl_ax = axes(fig2,'Position',[0 0 1 1],'Visible','off');
text(lbl_ax, (x1 + x4 + panel_w)/2, 0.04, '6-bridge Behavioral Accuracy', ...
    'Units','normalized','HorizontalAlignment','center','FontSize',14,'Color','k');
text(lbl_ax, 0.02, panel_bottom + panel_h/2, 'Average Classification Accuracy', ...
    'Units','normalized','Rotation',90,'HorizontalAlignment','center','FontSize',14,'Color','k');

% Force white background + black axes/ticks/labels on every real panel
set(all_axes, 'Box','off', 'TickDir','out', 'FontSize', 11, ...
    'Color','w', 'XColor','k', 'YColor','k');
for k = 1:numel(all_axes)
    all_axes(k).YAxis.Exponent = 0;
end

fig2.Units = 'inches';
fig2.Position(3) = 12.5;
fig2.Position(4) = 3.5;

outname2 = [base_path '/plots/Fig5_panelsCD.png'];
print(fig2, outname2, '-dpng', '-r600');
fprintf('Saved: %s\n', outname2);

end