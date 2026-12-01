%% plot_localiser_post_minus_pre_splitOddEven.m  (+ cluster perms overlays)
%% ===================== LOAD + SELECT SUBJECTS (robust) =====================
clear; close all; clc;

base_path = '../';

% --- your inclusion list ---
meg_SpecifySubjects          % provides sub_list (1x50 cell of SIDs like '501', ...)

% --- load master subject list (57 etc) ---
load(fullfile(base_path,'data','is.mat'),'is');   % is.fnSID

% --- load RSA file ---
infile = fullfile(base_path,'data','RSA','rsa_localiser_crossset_structural_L1_timecourses_FULL.mat');
S = load(infile);

% --- pick what you want from file ---
DELTA_L = -S.WITHIN_L;   % similarity (higher = more similar); size 2 x 55 x 101
DELTA_N = -S.WITHIN_N;

nFileSubj = size(DELTA_L, 2);

%% ---- STEP 1: get the *file subject IDs* in the SAME order as DELTA_* ----
% Preferred: RSA file stores sid_list_file (or similar) explicitly.
file_sid_var_candidates = {'sid_list_file','file_sids','sid_list','sid_list_all','subj_sids','SID_list'};
file_sids = [];

for v = 1:numel(file_sid_var_candidates)
    nm = file_sid_var_candidates{v};
    if isfield(S, nm)
        file_sids = S.(nm);
        break;
    end
end

% If not found, fall back to using S.subj_idx AS MASTER INDICES ONLY if it matches is.fnSID indexing.
% WARNING: this is ONLY valid if subj_idx are true indices into is.fnSID (not just 1:nFileSubj).
if isempty(file_sids)
    if isfield(S,'subj_idx')
        subj_idx_master = S.subj_idx(:);
        % If subj_idx is just 1:nFileSubj, this is NOT a master mapping.
        if isequal(subj_idx_master(:), (1:nFileSubj)') && numel(is.fnSID) ~= nFileSubj
            error(['RSA file does not contain file subject IDs, and S.subj_idx is just 1:%d ', ...
                   'while is.fnSID has %d entries. ', ...
                   'You MUST save the file subject IDs into the RSA file at compute-time (e.g., sid_list_file).'], ...
                   nFileSubj, numel(is.fnSID));
        end
        % Otherwise, treat as true master indices:
        file_sids = is.fnSID(subj_idx_master);
    else
        error(['RSA file does not contain a subject-id list (sid_list_file / file_sids / etc) ', ...
               'and also has no subj_idx. Cannot align subjects safely.']);
    end
end

% Normalize file_sids to cellstr row/col consistently
if isstring(file_sids), file_sids = cellstr(file_sids); end
file_sids = file_sids(:);                     % nFileSubj x 1 cellstr
assert(numel(file_sids) == nFileSubj, 'file_sids length (%d) != file subject axis (%d).', numel(file_sids), nFileSubj);

%% ---- STEP 2: normalize sub_list to cellstr (same format) ----
sub_list = sub_list(:);
for i = 1:numel(sub_list)
    if iscell(sub_list{i}), sub_list{i} = sub_list{i}{1}; end
    if isstring(sub_list{i}), sub_list{i} = char(sub_list{i}); end
end

%% ---- STEP 3: map sub_list -> file positions (THIS is the correct keep_pos) ----
[tf, keep_pos] = ismember(sub_list, file_sids);

if ~all(tf)
    missing = sub_list(~tf);
    fprintf('Missing %d requested subjects in RSA file:\n', numel(missing));
    disp(missing(:)');
    error('Some sub_list subjects are not present in the RSA file subject axis. See missing list above.');
end

% keep_pos is length(sub_list), values in 1..nFileSubj (can include >50, can have gaps)
fprintf('Keeping %d/%d requested subjects found in file.\n', numel(keep_pos), numel(sub_list));
fprintf('keep_pos range = [%d .. %d] within 1..%d\n', min(keep_pos), max(keep_pos), nFileSubj);

% Sanity: show first 10 mappings
disp([sub_list(1:min(10,end)) file_sids(keep_pos(1:min(10,end)))]);

%% ---- STEP 4: subset DELTA_* by FILE positions (correct) ----
DELTA_L = DELTA_L(:, keep_pos, :);     % 2 x 50 x 101
DELTA_N = DELTA_N(:, keep_pos, :);     % 2 x 50 x 101
sub_list_clean = sub_list;             % 50 x 1, same order as your inclusion list

%% ---- OPTIONAL: derive odd/even using the included subject IDs directly ----
subnum = nan(numel(sub_list_clean),1);
for i = 1:numel(sub_list_clean)
    m = regexp(sub_list_clean{i}, '\d+', 'match');
    subnum(i) = str2double(m{end});
end
isOdd  = mod(subnum,2)==1;
isEven = ~isOdd;

fprintf('Included: Odd=%d, Even=%d\n', sum(isOdd), sum(isEven));


included = keep_pos(:);           % indices into the RSA file subject axis
nIncluded = numel(included);      % #subjects you are plotting

%% --- compute post - pre per subject ---
dd_L = squeeze(DELTA_L(2, :, :) - DELTA_L(1, :, :)); % 4-state (letters)
dd_N = squeeze(DELTA_N(2, :, :) - DELTA_N(1, :, :)); % 6-state (numbers)

% Ensure subj x time
if size(dd_L,1) ~= numel(included), dd_L = dd_L'; end
if size(dd_N,1) ~= numel(included), dd_N = dd_N'; end

nT = size(dd_L,2);
time_vec = 1:nT;


%% ===================== MEAN & SEM BY GROUP =====================
[mL_even, seL_even] = mean_sem(dd_L(isEven,:));
[mL_odd,  seL_odd ] = mean_sem(dd_L(isOdd,:));
[mN_even, seN_even] = mean_sem(dd_N(isEven,:));
[mN_odd,  seN_odd ] = mean_sem(dd_N(isOdd,:));

%% ===================== PLOTTING PARAMS (Fig 3D STYLE) =====================
smoothing_fact_plots = 5;
ylims = [];                  % e.g., [-.04 .04]
stim_onset_idx = 21;

% colors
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

% smooth for plotting
mL_even_s  = smooth(mL_even(:),  smoothing_fact_plots)';  seL_even_s = smooth(seL_even(:), smoothing_fact_plots)';
mL_odd_s   = smooth(mL_odd(:),   smoothing_fact_plots)';  seL_odd_s  = smooth(seL_odd(:),  smoothing_fact_plots)';
mN_even_s  = smooth(mN_even(:),  smoothing_fact_plots)';  seN_even_s = smooth(seN_even(:), smoothing_fact_plots)';
mN_odd_s   = smooth(mN_odd(:),   smoothing_fact_plots)';  seN_odd_s  = smooth(seN_odd(:),  smoothing_fact_plots)';

%% ============================================================
%% Cluster permutation tests (Odd vs Even) + mixed ANOVA overlays
%% ============================================================
run_perm_test      = 1;
p_threshold        = 0.10;
num_permutations   = 1000;
two_sided          = 1;
num_clusters       = Inf;
dependent_samples  = 0;      % odd/even is between-subject

if run_perm_test == 1

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Parameters (separate these!)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    p_form         = p_threshold;   % cluster-forming threshold used INSIDE permutest (e.g., 0.10 or 0.05)
    alpha_cluster  = 0.05;          % corrected cluster-level alpha to DISPLAY as significant

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Prepare data for permutest: time x subj
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    data_4_odd  = permute(dd_L(isOdd ,:), [2 1]);
    data_4_even = permute(dd_L(isEven,:), [2 1]);
    data_6_odd  = permute(dd_N(isOdd ,:), [2 1]);
    data_6_even = permute(dd_N(isEven,:), [2 1]);

    % remove all-NaN subjects (recommended)
    data_4_odd(:,  all(isnan(data_4_odd),1))  = [];
    data_4_even(:, all(isnan(data_4_even),1)) = [];
    data_6_odd(:,  all(isnan(data_6_odd),1))  = [];
    data_6_even(:, all(isnan(data_6_even),1)) = [];

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Two-sample cluster tests (Odd vs Even) for 4 and 6
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    [cl4, pv4, ts4, perms4] = permutest( ...
        data_4_odd, data_4_even, dependent_samples, ...
        p_form, num_permutations, two_sided, num_clusters);

    % IMPORTANT: only mark clusters whose cluster-level p < alpha_cluster
    sig4 = pvals_to_sigmask(cl4, pv4, nT, alpha_cluster);

    [cl6, pv6, ts6, perms6] = permutest( ...
        data_6_even, data_6_odd, dependent_samples, ...
        p_form, num_permutations, two_sided, num_clusters);

    sig6 = pvals_to_sigmask(cl6, pv6, nT, alpha_cluster);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Mixed ANOVA (Group between, Factor within: 4 vs 6)
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    X_odd  = cat(3, permute(dd_L(isOdd ,:),[2 1]), permute(dd_N(isOdd ,:),[2 1]));   % time x nOdd  x 2
    X_even = cat(3, permute(dd_L(isEven,:),[2 1]), permute(dd_N(isEven,:),[2 1]));  % time x nEven x 2
    X      = cat(2, X_odd, X_even);                                                  % time x subj  x 2

    group = [ones(sum(isOdd),1); 2*ones(sum(isEven),1)];  % 1=Odd, 2=Even

    % Remove subjects that are all-NaN across both factors
    badS = squeeze(all(all(isnan(X),1),3));   % 1 x subj
    if any(badS)
        X(:,badS,:) = [];
        group(badS) = [];
    end

    [anova_clusters, anova_pvals, F_obs, F_perms] = permutest_anova_2x2_mixed( ...
        X, group, p_form, num_permutations, num_clusters);

    % Again: filter by corrected cluster-level p-values from the ANOVA
    sigF_group  = pvals_to_sigmask(anova_clusters.group,       anova_pvals.group,       nT, alpha_cluster);
    sigF_factor = pvals_to_sigmask(anova_clusters.factor,      anova_pvals.factor,      nT, alpha_cluster);
    sigF_inter  = pvals_to_sigmask(anova_clusters.interaction, anova_pvals.interaction, nT, alpha_cluster);

else
    error('Set run_perm_test=1 or implement loading from saved perm file.');
end

perm_dir = '../data/RSA/';
save(fullfile(perm_dir,'perm_localiser_roles.mat'), ...
     'cl4','pv4','ts4','perms4','sig4', ...
     'cl6','pv6','ts6','perms6','sig6', ...
     'anova_clusters','anova_pvals','F_obs','F_perms', ...
     'sigF_group','sigF_factor','sigF_inter', ...
     'p_form','alpha_cluster','num_permutations','two_sided','num_clusters');

%% ============================================================
%% Plot 1: Odd vs Even (two panels) + add cluster bars
%% ============================================================
h = figure;
set(h,'Color','w');
t = tiledlayout(1,2,'TileSpacing','loose','Padding','tight');

% -------- 4-state (letters) --------
ax1 = nexttile(t); hold on;
[hPe, hLe] = plot_shaded(time_vec, mL_even_s, seL_even_s, cols.k,     0.25);
[hPo, hLo] = plot_shaded(time_vec, mL_odd_s,  seL_odd_s,  cols.green, 0.25);
uistack(hPe,'bottom'); uistack(hPo,'bottom'); uistack(hLe,'top'); uistack(hLo,'top');

xlim([1 nT]); xticks(1:10:nT);
xticklabels([-0.2:.1:-0.1 0 0.1:.1:.8]); xtickangle(45);

if ~isempty(ylims), ylim(ylims); end
if ~isempty(ylims), yticks(ylims(1):.02:ylims(2)); end

set(gca,'FontSize',30,'TickDir','out','Color','w'); box off;
yline(0,'-','LineWidth',3); xline(stim_onset_idx,':','LineWidth',3);
set(findobj(gca,'type','line'),'linew',4); set(gca,'Color','white');
title('4-state graph: post - pre','FontSize',30);

add_sig_bar(ax1, sig4,       ylims, cols.green,  12);
add_sig_bar(ax1, sigF_inter, ylims, cols.gtrend,   8, 0.010);
add_sig_bar(ax1, sigF_group, ylims, cols.btrend,   8, 0.020);
add_sig_bar(ax1, sigF_factor,ylims, cols.dyellow,  8, 0.030);

% -------- 6-state (numbers) --------
ax2 = nexttile(t); hold on;
[hPe2, hLe2] = plot_shaded(time_vec, mN_even_s, seN_even_s, cols.k,     0.25);
[hPo2, hLo2] = plot_shaded(time_vec, mN_odd_s,  seN_odd_s,  cols.green, 0.25);
uistack(hPe2,'bottom'); uistack(hPo2,'bottom'); uistack(hLe2,'top'); uistack(hLo2,'top');

xlim([1 nT]); xticks(1:10:nT);
xticklabels([-0.2:.1:-0.1 0 0.1:.1:.8]); xtickangle(45);

if ~isempty(ylims), ylim(ylims); end
if ~isempty(ylims), yticks(ylims(1):.02:ylims(2)); end

set(gca,'FontSize',30,'TickDir','out','Color','w'); box off;
yline(0,'-','LineWidth',3); xline(stim_onset_idx,':','LineWidth',3);
set(findobj(gca,'type','line'),'linew',4); set(gca,'Color','white');
title('6-state graph: post - pre','FontSize',30);

add_sig_bar(ax2, sig6,       ylims, cols.k,      12);
add_sig_bar(ax2, sigF_inter, ylims, cols.gtrend,  8, 0.010);
add_sig_bar(ax2, sigF_group, ylims, cols.btrend,  8, 0.020);
add_sig_bar(ax2, sigF_factor,ylims, cols.dyellow, 8, 0.030);

legend([hLe hLo], {'Even','Odd'}, 'Location','best');
ylabel(t, '\Delta Similarity','FontSize',40);
xlabel(t, 'Time relative to stimulus onset (sec)','FontSize',40);

% save fig 1
exportResolution = 300; exportWidth = 1200; exportHeight = 800;
plot_dir = '../plots/';
exportFileName = fullfile(plot_dir, 'RSA_localiser_roles_2panel.png');
export_figure_png(h, exportFileName, exportWidth, exportHeight, exportResolution);

%% ============================================================
%% Plot 2: Odd - Even contrast (two lines: 4 vs 6) + add sig bars
%% ============================================================
diff_4 = mL_odd_s - mL_even_s;
diff_6 = mN_odd_s - mN_even_s;
diff_4_se = sqrt(seL_odd_s.^2 + seL_even_s.^2);
diff_6_se = sqrt(seN_odd_s.^2 + seN_even_s.^2);

h = figure; set(h,'Color','w');
tt = tiledlayout(1,1,'TileSpacing','loose','Padding','tight');
ax = nexttile(tt); hold on;

[hP4, hL4] = plot_shaded(time_vec, diff_4, diff_4_se, cols.green, 0.25);
[hP6, hL6] = plot_shaded(time_vec, diff_6, diff_6_se, cols.k,     0.25);
uistack(hP4,'bottom'); uistack(hP6,'bottom'); uistack(hL4,'top'); uistack(hL6,'top');

xlim([1 nT]); xticks(1:10:nT);
xticklabels([-0.2:.1:-0.1 0 0.1:.1:.8]); xtickangle(45);

if ~isempty(ylims), ylim(ylims); end
if ~isempty(ylims), yticks(ylims(1):.02:ylims(2)); end

set(gca,'FontSize',30,'TickDir','out','Color','w'); box off;
yline(0,'-','LineWidth',3); xline(stim_onset_idx,':','LineWidth',3);
set(findobj(gca,'type','line'),'linew',4); set(gca,'Color','white');

ylabel('\Delta Similarity','FontSize',40);
xlabel('Time relative to stimulus onset (sec)','FontSize',40);

add_sig_bar(ax, sigF_inter, ylims, cols.gtrend, 8, 0.010);

exportFileName = fullfile(plot_dir, 'RSA_localiser_roles_contrast.png');
export_figure_png(h, exportFileName, exportWidth, exportHeight, exportResolution);

%% ===================== helpers =====================
function [m, se] = mean_sem(X)
m = nanmean(X,1);
n = sum(isfinite(X),1);
se = nanstd(X,0,1) ./ sqrt(max(n,1));
end

function [hPatch, hLine] = plot_shaded(x, m, se, col, faceAlpha)
if nargin < 5 || isempty(faceAlpha), faceAlpha = 0.25; end
x = x(:)'; m = m(:)'; se = se(:)';
n = min([numel(x), numel(m), numel(se)]);
x=x(1:n); m=m(1:n); se=se(1:n);
upper = m + se; lower = m - se;
hPatch = patch([x fliplr(x)], [upper fliplr(lower)], col, ...
    'FaceAlpha', faceAlpha, 'EdgeColor', 'none', 'HandleVisibility','off');
hLine = plot(x, m, 'Color', col, 'LineWidth', 4);
end


function add_sig_bar(ax, sigVec, ylims, color, lw, yOffsetFrac)
% Draw cluster-wise significance bars for contiguous runs in sigVec
% sigVec: 1 x T logical or 0/1 vector
% ylims: [] or [ymin ymax]
% yOffsetFrac: vertical offset as fraction of y-range (default 0)

if nargin < 6 || isempty(yOffsetFrac)
    yOffsetFrac = 0;
end

axes(ax);
sigVec = sigVec(:)' > 0;

if ~any(sigVec)
    return;
end

% Determine y position
if isempty(ylims)
    yl = ylim(ax);
else
    yl = ylims;
end
y = yl(2) - 0.002 + yOffsetFrac * (yl(2) - yl(1));

% --- find contiguous clusters ---
d = diff([0 sigVec 0]);
starts = find(d == 1);
ends   = find(d == -1) - 1;

% --- draw one bar per cluster ---
for k = 1:numel(starts)
    line([starts(k), ends(k)], [y, y], ...
        'Color', color, ...
        'LineWidth', lw, ...
        'Clipping', 'on');
end
end


function export_figure_png(figHandle, exportFileName, exportWidth, exportHeight, exportResolution)
figHandle.Position(3) = exportWidth;
figHandle.Position(4) = exportHeight;
print(figHandle, exportFileName, '-dpng', ['-r', num2str(exportResolution)]);
end

function sig = clusters_to_sigmask(clusters, nT)
sig = zeros(1, nT);
if isempty(clusters), return; end

if islogical(clusters)
    c = clusters(:)';
    sig(1:min(nT,numel(c))) = double(c(1:min(nT,numel(c))));
    return;
end

if iscell(clusters)
    for i = 1:numel(clusters)
        if isempty(clusters{i}), continue; end
        idx = clusters{i}(:)';
        idx = idx(isfinite(idx) & idx>=1 & idx<=nT);
        sig(idx) = 1;
    end
    return;
end

if isnumeric(clusters)
    if isvector(clusters)
        if numel(clusters) == nT && all(ismember(unique(clusters(~isnan(clusters))), [0 1]))
            sig = double(clusters(:)');
        else
            idx = clusters(:)';
            idx = idx(isfinite(idx) & idx>=1 & idx<=nT);
            sig(idx) = 1;
        end
        return;
    end
    if size(clusters,2)==2
        for i = 1:size(clusters,1)
            a = clusters(i,1); b = clusters(i,2);
            if ~isfinite(a) || ~isfinite(b), continue; end
            a = max(1, round(a)); b = min(nT, round(b));
            if b>=a, sig(a:b)=1; end
        end
        return;
    end
end
end

%% ============================================================
%% 2x2 mixed ANOVA cluster-permutation helper
%% ============================================================
function [clusters, pvals, F_obs, F_perms] = permutest_anova_2x2_mixed(X, group, p_threshold, nPerm, num_clusters)
T = size(X,1);
S = size(X,2);
assert(size(X,3)==2, 'X must be time x subjects x 2');
assert(numel(group)==S, 'group length mismatch');

g1 = find(group==1);
g2 = find(group==2);

[Fg_obs, Ff_obs, Fi_obs] = compute_F_timecourses(X, g1, g2);
F_obs.group = Fg_obs(:)'; F_obs.factor = Ff_obs(:)'; F_obs.interaction = Fi_obs(:)';

Fthr_group  = finv(1-p_threshold, 1, max(S-2,1));
Fthr_within = finv(1-p_threshold, 1, max(S-1,1));

[clG_obs, sumG] = find_F_clusters(F_obs.group, Fthr_group,  num_clusters);
[clF_obs, sumF] = find_F_clusters(F_obs.factor, Fthr_within, num_clusters);
[clI_obs, sumI] = find_F_clusters(F_obs.interaction, Fthr_within, num_clusters);

clusters.group = clG_obs;
clusters.factor = clF_obs;
clusters.interaction = clI_obs;

maxSumG = zeros(nPerm,1);
maxSumF = zeros(nPerm,1);
maxSumI = zeros(nPerm,1);

for p = 1:nPerm
    perm_group = group(randperm(S));
    pg1 = find(perm_group==1);
    pg2 = find(perm_group==2);

    [Fg, Ff, Fi] = compute_F_timecourses(X, pg1, pg2);

    maxSumG(p) = max_cluster_sum(Fg, Fthr_group);
    maxSumF(p) = max_cluster_sum(Ff, Fthr_within);
    maxSumI(p) = max_cluster_sum(Fi, Fthr_within);
end

F_perms.group = maxSumG;
F_perms.factor = maxSumF;
F_perms.interaction = maxSumI;

pvals.group = cluster_pvals_from_maxdist(sumG, maxSumG);
pvals.factor = cluster_pvals_from_maxdist(sumF, maxSumF);
pvals.interaction = cluster_pvals_from_maxdist(sumI, maxSumI);
end

function [Fg, Ff, Fi] = compute_F_timecourses(X, g1, g2)
subj_mean = mean(X,3,'omitnan'); % time x subj
t_group  = two_sample_t_timecourse(subj_mean(:,g1), subj_mean(:,g2));
Fg = t_group.^2;

t_factor = paired_t_timecourse(X(:,:,2), X(:,:,1));
Ff = t_factor.^2;

d_g1 = X(:,g1,2) - X(:,g1,1);
d_g2 = X(:,g2,2) - X(:,g2,1);
t_int = two_sample_t_timecourse(d_g1, d_g2);
Fi = t_int.^2;
end

function t = two_sample_t_timecourse(A, B)
T = size(A,1);
t = nan(T,1);
for tt = 1:T
    a = A(tt,:); b = B(tt,:);
    a = a(isfinite(a)); b = b(isfinite(b));
    na = numel(a); nb = numel(b);
    if na<2 || nb<2, continue; end
    ma = mean(a); mb = mean(b);
    va = var(a,0); vb = var(b,0);
    sp = sqrt(va/na + vb/nb);
    if sp==0 || ~isfinite(sp), continue; end
    t(tt) = (ma-mb) / sp;
end
end

function t = paired_t_timecourse(A, B)
T = size(A,1);
t = nan(T,1);
for tt = 1:T
    a = A(tt,:); b = B(tt,:);
    ok = isfinite(a) & isfinite(b);
    d = a(ok) - b(ok);
    n = numel(d);
    if n<2, continue; end
    md = mean(d);
    sd = std(d,0);
    if sd==0 || ~isfinite(sd), continue; end
    t(tt) = md / (sd/sqrt(n));
end
end

function [clusters, clusterSums] = find_F_clusters(F, Fthr, num_clusters)
F = F(:)'; % row
T = numel(F);

above = isfinite(F) & (F > Fthr);
clusters = {};
clusterSums = [];

if ~any(above), return; end

idx = find(above);
d = diff(idx);

startPos = [1, find(d > 1) + 1];
endPos   = [find(d > 1), numel(idx)];

for ii = 1:numel(startPos)
    a = idx(startPos(ii));
    b = idx(endPos(ii));
    a = max(1, min(T, a));
    b = max(1, min(T, b));
    cl = a:b;
    clusters{end+1,1} = cl; %#ok<AGROW>
    clusterSums(end+1,1) = sum(F(cl), 'omitnan'); %#ok<AGROW>
end

[~, ord] = sort(clusterSums, 'descend');
ord = ord(1:min(num_clusters, numel(ord)));
clusters = clusters(ord);
clusterSums = clusterSums(ord);
end

function m = max_cluster_sum(F, Fthr)
[~, sums] = find_F_clusters(F, Fthr, 999999);
if isempty(sums), m = 0; else, m = max(sums); end
end

function p = cluster_pvals_from_maxdist(obsSums, maxDist)
if isempty(obsSums), p = []; return; end
p = nan(numel(obsSums),1);
for i = 1:numel(obsSums)
    p(i) = (sum(maxDist >= obsSums(i)) + 1) / (numel(maxDist) + 1);
end
end




function sig = pvals_to_sigmask(clusters, pvals, nT, alpha)
sig = zeros(1,nT);

if isempty(clusters) || isempty(pvals), return; end
if ~iscell(clusters)
    error('pvals_to_sigmask expects clusters to be a cell array.');
end

sigCl = find(pvals(:) < alpha);
for ii = 1:numel(sigCl)
    idx = clusters{sigCl(ii)};
    if isempty(idx), continue; end
    idx = idx(:)';
    idx = idx(isfinite(idx) & idx>=1 & idx<=nT);
    sig(idx) = 1;
end
end



% %% plot_localiser_post_minus_pre_splitOddEven.m  (+ cluster perms overlays)
% clear; close all; clc;
% 
% base_path = '../';
% load(fullfile(base_path,'data','is.mat'));  % is.fnSID, is.nSubj
% 
% infile = fullfile(base_path,'data','RSA','rsa_localiser_crossset_structural_L1_timecourses_FULL.mat');
% S = load(infile);
% 
% % Choose what to plot 
% % DELTA_L = S.WITHIN_L;   
% % DELTA_N = S.WITHIN_N;
% 
% DELTA_L = -S.WITHIN_L;   % now similarity (higher = more similar)
% DELTA_N = -S.WITHIN_N;
% 
% plot_dir = fullfile(base_path,'plots');
% 
% if isfield(S,'subj_idx')
%     subj_idx = S.subj_idx(:);
% else
%     subj_idx = (1:is.nSubj)';
% end
% 
% %% --- determine odd/even groups from SID numeric chunk ---
% isOdd = false(numel(subj_idx),1);
% for ii = 1:numel(subj_idx)
%     sid = is.fnSID{subj_idx(ii)};
%     subnum = regexp(char(sid), '\d+', 'match');
%     if isempty(subnum)
%         error('Could not extract numeric subject ID from sid="%s"', sid);
%     end
%     subnum = str2double(subnum{end});
%     isOdd(ii) = mod(subnum,2)==1;
% end
% isEven = ~isOdd;
% 
% %% --- compute post - pre per subject ---
% dd_L = squeeze(DELTA_L(2, :, :) - DELTA_L(1, :, :)); % 4-state (letters)
% dd_N = squeeze(DELTA_N(2, :, :) - DELTA_N(1, :, :)); % 6-state (numbers)
% 
% if size(dd_L,1) ~= numel(subj_idx), dd_L = dd_L'; end
% if size(dd_N,1) ~= numel(subj_idx), dd_N = dd_N'; end
% 
% nT = size(dd_L,2);
% time_vec = 1:nT;
% 
% %% --- mean & SEM by group ---
% [mL_even, seL_even] = mean_sem(dd_L(isEven,:));
% [mL_odd,  seL_odd ] = mean_sem(dd_L(isOdd,:));
% [mN_even, seN_even] = mean_sem(dd_N(isEven,:));
% [mN_odd,  seN_odd ] = mean_sem(dd_N(isOdd,:));
% 
% %% --- plotting params (Fig 3D style) ---
% smoothing_fact_plots = 5;
% ylims = [];                  % e.g., [-.04 .04]
% stim_onset_idx = 21;
% 
% %specify colors
% cols = [];
% cols.k = [0 0 0];
% cols.b = [0 .058 .686];
% cols.y = [1  .828 0];
% cols.grey = [0.7843 0.7843 0.7843];
% cols.dgrey = [0.1922 0.2000 0.2078];
% cols.green = [0 186 85]/255;
% cols.lblue = [10 118 194]/255;
% cols.ytrend = [150 150 105]/255;
% cols.btrend = [110 110 150]/255;
% cols.gtrend = [80 120 90]/255;
% cols.purple = [151 99 179]/255;
% cols.dpurple = [0.400 0.100 0.500];
% cols.dyellow = [0.9290 0.6940 0.1250];
% cols.dred = [0.6350 0.0780 0.1840];
% cols.lgreen = [0.4660 0.6740 0.1880];
% 
% 
% % smooth for plotting
% mL_even_s  = smooth(mL_even(:),  smoothing_fact_plots)';  seL_even_s = smooth(seL_even(:), smoothing_fact_plots)';
% mL_odd_s   = smooth(mL_odd(:),   smoothing_fact_plots)';  seL_odd_s  = smooth(seL_odd(:),  smoothing_fact_plots)';
% mN_even_s  = smooth(mN_even(:),  smoothing_fact_plots)';  seN_even_s = smooth(seN_even(:), smoothing_fact_plots)';
% mN_odd_s   = smooth(mN_odd(:),   smoothing_fact_plots)';  seN_odd_s  = smooth(seN_odd(:),  smoothing_fact_plots)';
% 
% %% ============================================================
% %% Cluster permutation tests (Odd vs Even) + mixed ANOVA overlays
% %% ============================================================
% run_perm_test      = 1;    
% p_threshold        = 0.05;
% num_permutations   = 1000;
% two_sided          = 1;
% num_clusters       = Inf;
% dependent_samples  = 0;      % odd/even is between-subject
% 
% if run_perm_test == 1
%     % data matrices for permutest: time x subjects
%     data_4_odd  = permute(dd_L(isOdd ,:), [2 1]);
%     data_4_even = permute(dd_L(isEven,:), [2 1]);
%     data_6_odd  = permute(dd_N(isOdd ,:), [2 1]);
%     data_6_even = permute(dd_N(isEven,:), [2 1]);
% 
%     % two-sample cluster tests (Odd vs Even) separately for 4 and 6
%     [cl4, pv4, ts4, perms4] = permutest(data_4_odd, data_4_even, dependent_samples, ...
%         p_threshold, num_permutations, two_sided, num_clusters);
% 
%     sig4 = clusters_to_sigmask(cl4, nT);
% 
% 
%     [cl6, pv6, ts6, perms6] = permutest(data_6_odd, data_6_even, dependent_samples, ...
%         p_threshold, num_permutations, two_sided, num_clusters);
% 
%     sig6 = clusters_to_sigmask(cl6, nT);
% 
%     % mixed ANOVA (Group between, Factor within: 4 vs 6)
%     X_odd  = cat(3, permute(dd_L(isOdd ,:),[2 1]), permute(dd_N(isOdd ,:),[2 1]));  % time x nOdd x 2
%     X_even = cat(3, permute(dd_L(isEven,:),[2 1]), permute(dd_N(isEven,:),[2 1])); % time x nEven x 2
%     X = cat(2, X_odd, X_even); % time x subjects x 2
%     group = [ones(sum(isOdd),1); 2*ones(sum(isEven),1)]; % 1=Odd, 2=Even
% 
%     [anova_clusters, anova_pvals, F_obs, F_perms] = permutest_anova_2x2_mixed( ...
%         X, group, p_threshold, num_permutations, num_clusters);
% 
%     sigF_group = zeros(1,nT);
%     if ~isempty(anova_clusters.group) && ~isempty(anova_clusters.group{1,1})
%         sigF_group(anova_clusters.group{1,1}) = 1;
%     end
% 
%     sigF_factor = zeros(1,nT);
%     if ~isempty(anova_clusters.factor) && ~isempty(anova_clusters.factor{1,1})
%         sigF_factor(anova_clusters.factor{1,1}) = 1;
%     end
% 
%     sigF_inter = zeros(1,nT);
%     if ~isempty(anova_clusters.interaction) && ~isempty(anova_clusters.interaction{1,1})
%         sigF_inter(anova_clusters.interaction{1,1}) = 1;
%     end
% 
% else
%     P = load(out_perm_file);
%     sig4 = P.sig4; sig6 = P.sig6;
%     sigF_group = P.sigF_group;
%     sigF_factor = P.sigF_factor;
%     sigF_inter = P.sigF_inter;
% end
% 
% %% ============================================================
% %% Plot 1: Odd vs Even (two panels) + add cluster bars
% %% ============================================================
% h = figure;
% set(h,'Color','w');
% t = tiledlayout(1,2,'TileSpacing','loose','Padding','tight');
% 
% % -------- 4-state (letters) --------
% ax1 = nexttile(t); hold on;
% [hPe, hLe] = plot_shaded(time_vec, mL_even_s, seL_even_s, cols.k,     0.25);
% [hPo, hLo] = plot_shaded(time_vec, mL_odd_s,  seL_odd_s,  cols.green, 0.25);
% uistack(hPe,'bottom'); uistack(hPo,'bottom'); uistack(hLe,'top'); uistack(hLo,'top');
% 
% xlim([1 nT]); xticks(1:10:nT);
% xticklabels([-0.2:.1:-0.1 0 0.1:.1:.8]); xtickangle(45);
% 
% if ~isempty(ylims), ylim(ylims); end
% if ~isempty(ylims), yticks(ylims(1):.02:ylims(2)); end
% 
% set(gca,'FontSize',30,'TickDir','out','Color','w'); box off;
% yline(0,'-','LineWidth',3); xline(stim_onset_idx,':','LineWidth',3);
% set(findobj(gca,'type','line'),'linew',4); set(gca,'Color','white');
% title('4-state graph: post - pre','FontSize',30);
% 
% % Add Odd vs Even cluster significance for 4-state (t-test)
% add_sig_bar(ax1, sig4, ylims, cols.green, 12);
% 
% % Add ANOVA interaction (optional) on same axes (draw slightly above)
% add_sig_bar(ax1, sigF_inter, ylims, cols.gtrend, 8, 0.010); % offset
% add_sig_bar(ax1, sigF_group, ylims, cols.btrend, 8, 0.010);    % group
% add_sig_bar(ax1, sigF_factor, ylims, cols.dyellow, 8, 0.010);    % factor
% 
% % -------- 6-state (numbers) --------
% ax2 = nexttile(t); hold on;
% [hPe2, hLe2] = plot_shaded(time_vec, mN_even_s, seN_even_s, cols.k,     0.25);
% [hPo2, hLo2] = plot_shaded(time_vec, mN_odd_s,  seN_odd_s,  cols.green, 0.25);
% uistack(hPe2,'bottom'); uistack(hPo2,'bottom'); uistack(hLe2,'top'); uistack(hLo2,'top');
% 
% xlim([1 nT]); xticks(1:10:nT);
% xticklabels([-0.2:.1:-0.1 0 0.1:.1:.8]); xtickangle(45);
% 
% if ~isempty(ylims), ylim(ylims); end
% if ~isempty(ylims), yticks(ylims(1):.02:ylims(2)); end
% 
% set(gca,'FontSize',30,'TickDir','out','Color','w'); box off;
% yline(0,'-','LineWidth',3); xline(stim_onset_idx,':','LineWidth',3);
% set(findobj(gca,'type','line'),'linew',4); set(gca,'Color','white');
% title('6-state graph: post - pre','FontSize',30);
% 
% add_sig_bar(ax2, sig6, ylims, cols.k, 12);
% 
% add_sig_bar(ax2, sigF_inter, ylims, cols.gtrend, 8, 0.010);
% add_sig_bar(ax2, sigF_group, ylims, cols.btrend, 8, 0.010);    % group
% add_sig_bar(ax2, sigF_factor, ylims, cols.dyellow, 8, 0.010);    % factor
% 
% legend([hLe hLo], {'Even','Odd'}, 'Location','best');
% ylabel(t, '\Delta Similarity','FontSize',40);
% xlabel(t, 'Time relative to stimulus onset (sec)','FontSize',40);
% 
% 
% % --- save fig 1 ---
% exportResolution = 300;   % DPI
% exportWidth  = 1200;      % px
% exportHeight = 800;       % px
% 
% exportFileName = fullfile(plot_dir, 'RSA_localiser_roles_2panel.png');
% export_figure_png(h, exportFileName, exportWidth, exportHeight, exportResolution);
% 
% 
% %% ============================================================
% %% Plot 2: Odd - Even contrast (two lines: 4 vs 6) + add sig bars
% %% ============================================================
% diff_4 = mL_odd_s - mL_even_s;
% diff_6 = mN_odd_s - mN_even_s;
% diff_4_se = sqrt(seL_odd_s.^2 + seL_even_s.^2);
% diff_6_se = sqrt(seN_odd_s.^2 + seN_even_s.^2);
% 
% h = figure; set(h,'Color','w');
% tt = tiledlayout(1,1,'TileSpacing','loose','Padding','tight');
% ax = nexttile(tt); hold on;
% 
% [hP4, hL4] = plot_shaded(time_vec, diff_4, diff_4_se, cols.green, 0.25);
% [hP6, hL6] = plot_shaded(time_vec, diff_6, diff_6_se, cols.k,     0.25);
% uistack(hP4,'bottom'); uistack(hP6,'bottom'); uistack(hL4,'top'); uistack(hL6,'top');
% 
% xlim([1 nT]); xticks(1:10:nT);
% xticklabels([-0.2:.1:-0.1 0 0.1:.1:.8]); xtickangle(45);
% 
% if ~isempty(ylims), ylim(ylims); end
% if ~isempty(ylims), yticks(ylims(1):.02:ylims(2)); end
% 
% set(gca,'FontSize',30,'TickDir','out','Color','w'); box off;
% yline(0,'-','LineWidth',3); xline(stim_onset_idx,':','LineWidth',3);
% set(findobj(gca,'type','line'),'linew',4); set(gca,'Color','white');
% 
% % legend([hL4 hL6], {'4-state','6-state'}, 'Location','best');
% ylabel('\Delta Similarity','FontSize',40);
% xlabel('Time relative to stimulus onset (sec)','FontSize',40);
% 
% % add_sig_bar(ax, sigF_group, ylims, cols.btrend, 8, 0.010);    % group
% % add_sig_bar(ax, sigF_factor, ylims, cols.dyellow, 8, 0.010);    % factor
% add_sig_bar(ax, sigF_inter, ylims, cols.gtrend, 8, 0.010);    % interaction
% % add_sig_bar(ax, sig4, ylims, cols.green, 12);
% % add_sig_bar(ax, sig6, ylims, cols.k, 12);
% 
% 
% exportFileName = fullfile(plot_dir, 'RSA_localiser_roles_contrast.png');
% export_figure_png(h, exportFileName, exportWidth, exportHeight, exportResolution);
% 
% 
% %% ===================== helpers =====================
% function [m, se] = mean_sem(X)
% m = nanmean(X,1);
% n = sum(isfinite(X),1);
% se = nanstd(X,0,1) ./ sqrt(max(n,1));
% end
% 
% function [hPatch, hLine] = plot_shaded(x, m, se, col, faceAlpha)
% if nargin < 5 || isempty(faceAlpha), faceAlpha = 0.25; end
% x = x(:)'; m = m(:)'; se = se(:)';
% n = min([numel(x), numel(m), numel(se)]);
% x=x(1:n); m=m(1:n); se=se(1:n);
% upper = m + se; lower = m - se;
% hPatch = patch([x fliplr(x)], [upper fliplr(lower)], col, ...
%     'FaceAlpha', faceAlpha, 'EdgeColor', 'none', 'HandleVisibility','off');
% hLine = plot(x, m, 'Color', col, 'LineWidth', 4);
% end
% 
% function add_sig_bar(ax, sigVec, ylims, color, lw, yOffsetFrac)
% % Draw a thick line segment over the first..last significant index
% % sigVec: 1 x T with 1 for significant timepoints
% % ylims: [] or [ymin ymax]
% % yOffsetFrac: optional upward offset as fraction of y-range (default 0)
% if nargin < 6 || isempty(yOffsetFrac), yOffsetFrac = 0; end
% 
% axes(ax);
% sigVec = sigVec(:)';
% 
% if ~any(sigVec==1), return; end
% firstIndex = find(sigVec==1, 1, 'first');
% lastIndex  = find(sigVec==1, 1, 'last');
% 
% if isempty(ylims)
%     yl = ylim(ax);
% else
%     yl = ylims;
% end
% 
% y = yl(2) - 0.002 + yOffsetFrac*(yl(2)-yl(1));
% line([firstIndex, lastIndex], [y, y], 'Color', color, 'LineWidth', lw);
% end
% 
% %% ============================================================
% %% 2x2 mixed ANOVA cluster-permutation helper
% %% (Needs permutest.m in path; this function is self-contained.)
% %% ============================================================
% function [clusters, pvals, F_obs, F_perms] = permutest_anova_2x2_mixed(X, group, p_threshold, nPerm, num_clusters)
% T = size(X,1);
% S = size(X,2);
% assert(size(X,3)==2, 'X must be time x subjects x 2');
% assert(numel(group)==S, 'group length mismatch');
% 
% g1 = find(group==1);
% g2 = find(group==2);
% 
% [Fg_obs, Ff_obs, Fi_obs] = compute_F_timecourses(X, g1, g2);
% F_obs.group = Fg_obs(:)'; F_obs.factor = Ff_obs(:)'; F_obs.interaction = Fi_obs(:)';
% 
% Fthr_group  = finv(1-p_threshold, 1, max(S-2,1));
% Fthr_within = finv(1-p_threshold, 1, max(S-1,1));
% 
% [clG_obs, sumG] = find_F_clusters(F_obs.group, Fthr_group,  num_clusters);
% [clF_obs, sumF] = find_F_clusters(F_obs.factor, Fthr_within, num_clusters);
% [clI_obs, sumI] = find_F_clusters(F_obs.interaction, Fthr_within, num_clusters);
% 
% clusters.group = clG_obs;
% clusters.factor = clF_obs;
% clusters.interaction = clI_obs;
% 
% maxSumG = zeros(nPerm,1);
% maxSumF = zeros(nPerm,1);
% maxSumI = zeros(nPerm,1);
% 
% for p = 1:nPerm
%     perm_group = group(randperm(S));
%     pg1 = find(perm_group==1);
%     pg2 = find(perm_group==2);
% 
%     [Fg, Ff, Fi] = compute_F_timecourses(X, pg1, pg2);
% 
%     maxSumG(p) = max_cluster_sum(Fg.^1, Fthr_group);
%     maxSumF(p) = max_cluster_sum(Ff.^1, Fthr_within);
%     maxSumI(p) = max_cluster_sum(Fi.^1, Fthr_within);
% end
% 
% F_perms.group = maxSumG;
% F_perms.factor = maxSumF;
% F_perms.interaction = maxSumI;
% 
% pvals.group = cluster_pvals_from_maxdist(sumG, maxSumG);
% pvals.factor = cluster_pvals_from_maxdist(sumF, maxSumF);
% pvals.interaction = cluster_pvals_from_maxdist(sumI, maxSumI);
% end
% 
% function [Fg, Ff, Fi] = compute_F_timecourses(X, g1, g2)
% subj_mean = mean(X,3,'omitnan'); % time x subj
% t_group  = two_sample_t_timecourse(subj_mean(:,g1), subj_mean(:,g2));
% Fg = t_group.^2;
% 
% t_factor = paired_t_timecourse(X(:,:,2), X(:,:,1));
% Ff = t_factor.^2;
% 
% d_g1 = X(:,g1,2) - X(:,g1,1);
% d_g2 = X(:,g2,2) - X(:,g2,1);
% t_int = two_sample_t_timecourse(d_g1, d_g2);
% Fi = t_int.^2;
% end
% 
% function t = two_sample_t_timecourse(A, B)
% T = size(A,1);
% t = nan(T,1);
% for tt = 1:T
%     a = A(tt,:); b = B(tt,:);
%     a = a(isfinite(a)); b = b(isfinite(b));
%     na = numel(a); nb = numel(b);
%     if na<2 || nb<2, continue; end
%     ma = mean(a); mb = mean(b);
%     va = var(a,0); vb = var(b,0);
%     sp = sqrt(va/na + vb/nb);
%     if sp==0 || ~isfinite(sp), continue; end
%     t(tt) = (ma-mb) / sp;
% end
% end
% 
% function t = paired_t_timecourse(A, B)
% T = size(A,1);
% t = nan(T,1);
% for tt = 1:T
%     a = A(tt,:); b = B(tt,:);
%     ok = isfinite(a) & isfinite(b);
%     d = a(ok) - b(ok);
%     n = numel(d);
%     if n<2, continue; end
%     md = mean(d);
%     sd = std(d,0);
%     if sd==0 || ~isfinite(sd), continue; end
%     t(tt) = md / (sd/sqrt(n));
% end
% end
% 
% function [clusters, clusterSums] = find_F_clusters(F, Fthr, num_clusters)
% % Threshold F, find contiguous clusters on the time axis, and keep up to
% % num_clusters largest clusters by cluster sum (sum of F in cluster).
% %
% % F: 1xT or Tx1
% % Returns:
% %   clusters: cell array, each cell is a vector of time indices
% %   clusterSums: cluster sum statistic per cluster
% 
% F = F(:)'; % row
% T = numel(F);
% 
% above = isfinite(F) & (F > Fthr);
% clusters = {};
% clusterSums = [];
% 
% if ~any(above)
%     return;
% end
% 
% idx = find(above); % row is fine here
% d = diff(idx);
% 
% % starts are first idx and any idx following a gap
% startPos = [1, find(d > 1) + 1];
% % ends are any idx before a gap and the last idx
% endPos   = [find(d > 1), numel(idx)];
% 
% for ii = 1:numel(startPos)
%     a = idx(startPos(ii));
%     b = idx(endPos(ii));
% 
%     % safety
%     a = max(1, min(T, a));
%     b = max(1, min(T, b));
% 
%     cl = a:b;
%     clusters{end+1,1} = cl; %#ok<AGROW>
%     clusterSums(end+1,1) = sum(F(cl), 'omitnan'); %#ok<AGROW>
% end
% 
% % keep top clusters by sum
% [~, ord] = sort(clusterSums, 'descend');
% ord = ord(1:min(num_clusters, numel(ord)));
% 
% clusters = clusters(ord);
% clusterSums = clusterSums(ord);
% end
% 
% 
% 
% 
% function m = max_cluster_sum(F, Fthr)
% [~, sums] = find_F_clusters(F, Fthr, 999999);
% if isempty(sums), m = 0; else, m = max(sums); end
% end
% 
% function p = cluster_pvals_from_maxdist(obsSums, maxDist)
% if isempty(obsSums), p = []; return; end
% p = nan(numel(obsSums),1);
% for i = 1:numel(obsSums)
%     p(i) = (sum(maxDist >= obsSums(i)) + 1) / (numel(maxDist) + 1);
% end
% end
% 
% 
% 
% function sig = clusters_to_sigmask(clusters, nT)
% % Convert permutest cluster output to a 1 x nT significance mask.
% % Supports:
% %   - cell array of index vectors (clusters{1} = [idx...])
% %   - numeric index vector (e.g., [5 6 7])
% %   - logical vector mask (length nT)
% %   - Nx2 [start end] intervals
% %   - empty / [] (returns zeros)
% 
% sig = zeros(1, nT);
% 
% if isempty(clusters)
%     return;
% end
% 
% % Case: logical mask
% if islogical(clusters)
%     c = clusters(:)';
%     if numel(c) == nT
%         sig = double(c);
%     else
%         sig(1:min(nT,numel(c))) = double(c(1:min(nT,numel(c))));
%     end
%     return;
% end
% 
% % Case: cell array of clusters
% if iscell(clusters)
%     % Use first cluster by default (like your original code)
%     if isempty(clusters{1})
%         return;
%     end
%     idx = clusters{1};
%     idx = idx(:)';
%     idx = idx(isfinite(idx));
%     idx = idx(idx>=1 & idx<=nT);
%     sig(idx) = 1;
%     return;
% end
% 
% % Case: numeric
% if isnumeric(clusters)
%     if isvector(clusters)
%         % either indices or a 0/1 mask
%         if numel(clusters) == nT && all(ismember(unique(clusters(~isnan(clusters))), [0 1]))
%             sig = double(clusters(:)');
%             return;
%         else
%             idx = clusters(:)';
%             idx = idx(isfinite(idx));
%             idx = idx(idx>=1 & idx<=nT);
%             sig(idx) = 1;
%             return;
%         end
%     end
% 
%     % Case: Nx2 intervals [start end]
%     if size(clusters,2) == 2
%         for i = 1:size(clusters,1)
%             a = clusters(i,1); b = clusters(i,2);
%             if ~isfinite(a) || ~isfinite(b), continue; end
%             a = max(1, round(a));
%             b = min(nT, round(b));
%             if b >= a
%                 sig(a:b) = 1;
%             end
%         end
%         return;
%     end
% end
% 
% warning('clusters_to_sigmask:UnsupportedType', ...
%     'Unsupported cluster output type: %s. Returning zeros.', class(clusters));
% end
% 
% 
% function export_figure_png(figHandle, exportFileName, exportWidth, exportHeight, exportResolution)
% figHandle.Position(3) = exportWidth;
% figHandle.Position(4) = exportHeight;
% print(figHandle, exportFileName, '-dpng', ['-r', num2str(exportResolution)]);
% end
