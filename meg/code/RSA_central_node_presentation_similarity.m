%% RSA_central_node_presentation_similarity.m
%
% Cross-phase similarity for CENTRAL nodes, comparing 1st vs 2nd
% presentation slots between prior and transfer phases.
%
% Runs for ALL subjects:
%   Even subjects: prior = bridge graph, transfer = bridge graph
%   Odd subjects:  prior = line graph,   transfer = bridge graph
%
% Central node identification:
%   Bridge (even prior, all transfer):
%     Bridge template C-I-B-C-C-I-B-C, ROLE_AT_STEP_BRIDGE = [3 2 1 3 3 2 1 3]
%     Central A = number at steps 1 & 4
%     Central B = number at steps 5 & 8
%
%   Line (odd prior only):
%     Degree-based roles (as in assign_roles_line_or_bridge):
%       boundary     = deg==1
%       intermediate = neighbour of boundary (not boundary itself)
%       central      = remaining (role==3)
%     Two central nodes ordered by first appearance in prior trial list:
%       Central A = whichever central node appears first
%       Central B = the other central node
%
% 1st vs 2nd presentation slot:
%   Defined by trial order within each phase — 1st and 2nd occurrence
%   of that number in the full trial list of that phase.
%
% GLM structure — 4 GLMs per subject (prior x slot, transfer x slot):
%   prior_slot1 : trials = 1st occurrence of each number in prior
%   prior_slot2 : trials = 2nd occurrence of each number in prior
%   trans_slot1 : trials = 1st occurrence of each number in transfer
%   trans_slot2 : trials = 2nd occurrence of each number in transfer
%   Each slot has exactly nNums trials (one per number), so letter regressors
%   cannot be included (system would be underdetermined: nNums trials < nLetters+nNums regressors).
%   Each GLM: Y ~ X_numbers only  (nNums trials x nNums regressors — exactly determined).
%   Number betas extracted directly.
%
% 4 L1 distances averaged per timepoint → SIMILARITY(subj, t):
%   1. L1( beta_prior_1st[centralA],  beta_trans_2nd[centralA] )
%   2. L1( beta_prior_2nd[centralA],  beta_trans_1st[centralA] )
%   3. L1( beta_prior_1st[centralB],  beta_trans_2nd[centralB] )
%   4. L1( beta_prior_2nd[centralB],  beta_trans_1st[centralB] )

clear; close all; clc;

base_path = '../';
load(fullfile(base_path,'data','is.mat'));  % expects is.fnSID, is.nSubj

outdir = fullfile(base_path,'data','RSA');
if ~exist(outdir,'dir'), mkdir(outdir); end

% ---------------- options ----------------
NUM_STATES_EXPECTED = 6;
SEQ_LEN_BRIDGE      = 8;
ROLE_AT_STEP_BRIDGE = [3 2 1 3 3 2 1 3];  % C I B C C I B C  (1=B,2=I,3=C)

% Steps in the bridge template for each central node
CENTRAL_A_STEPS = [1 4];
CENTRAL_B_STEPS = [5 8];

MIN_VALID_TRIALS_MARGIN = 1;
% ----------------------------------------

num_subjects = is.nSubj;

SIMILARITY       = [];   % allocated on first valid subject → [subj x time]
valid_subject    = false(num_subjects, 1);

% Bookkeeping
centralA_prior_num_all = nan(num_subjects, 1);
centralB_prior_num_all = nan(num_subjects, 1);
centralA_trans_num_all = nan(num_subjects, 1);
centralB_trans_num_all = nan(num_subjects, 1);
priorGraphType_all     = strings(num_subjects, 1);

for iSj = 1:num_subjects

    sid = is.fnSID{iSj};
    fprintf('\n=== Subject %s (%d/%d) ===\n', sid, iSj, num_subjects);
    tic;

    % ---- determine graph type from subject number ----
    subnum_tok = regexp(char(sid), '\d+', 'match');
    if isempty(subnum_tok)
        error('Could not parse subject number from sid="%s"', sid);
    end
    subnum = str2double(subnum_tok{end});

    if mod(subnum, 2) == 1
        priorGraphType = "line";
    else
        priorGraphType = "bridge";
    end
    priorGraphType_all(iSj) = priorGraphType;

    % ---- load data ----
    subjfile = fullfile(base_path,'data','raw',[sid '_datasets.mat']);
    if ~exist(subjfile,'file')
        warning('Missing %s — skipping', subjfile);
        continue;
    end

    S = load(subjfile);
    if ~isfield(S,'data_main_prior') || ~isfield(S,'data_main_trans') || ...
       ~isfield(S,'labels_main_prior') || ~isfield(S,'labels_main_trans')
        warning('Missing required vars in %s — skipping', subjfile);
        continue;
    end

    data_prior   = S.data_main_prior;   % sensors x time x trials
    data_trans   = S.data_main_trans;
    labels_prior = S.labels_main_prior;
    labels_trans = S.labels_main_trans;

    [nSensors, nT, nTrialsPrior] = size(data_prior);
    [~,        ~,  nTrialsTrans] = size(data_trans);

    %% ---- parse labels ----
    [~, nums_prior] = parse_labels(labels_prior, nTrialsPrior);
    [~, nums_trans] = parse_labels(labels_trans, nTrialsTrans);

    %% ---- canonical sets ----
    unique_nums = unique([nums_prior; nums_trans]);
    unique_nums = unique_nums(~isnan(unique_nums));
    nNums       = numel(unique_nums);

    if nNums ~= NUM_STATES_EXPECTED
        warning('Subject %s: %d unique nums (expected %d). Skipping.', sid, nNums, NUM_STATES_EXPECTED);
        continue;
    end

    %% ---- identify Central A and Central B ----

    % Transfer is always bridge
    centralA_trans = identify_central_bridge(nums_trans, CENTRAL_A_STEPS, SEQ_LEN_BRIDGE);
    centralB_trans = identify_central_bridge(nums_trans, CENTRAL_B_STEPS, SEQ_LEN_BRIDGE);

    if isnan(centralA_trans) || isnan(centralB_trans)
        warning('Subject %s: could not identify transfer central nodes. Skipping.', sid);
        continue;
    end
    if centralA_trans == centralB_trans
        warning('Subject %s: transfer Central A == Central B (%d). Skipping.', sid, centralA_trans);
        continue;
    end

    % Prior depends on graph type
    if priorGraphType == "bridge"
        centralA_prior = identify_central_bridge(nums_prior, CENTRAL_A_STEPS, SEQ_LEN_BRIDGE);
        centralB_prior = identify_central_bridge(nums_prior, CENTRAL_B_STEPS, SEQ_LEN_BRIDGE);

        if isnan(centralA_prior) || isnan(centralB_prior)
            warning('Subject %s: could not identify bridge prior central nodes. Skipping.', sid);
            continue;
        end
        if centralA_prior == centralB_prior
            warning('Subject %s: prior Central A == Central B (%d). Skipping.', sid, centralA_prior);
            continue;
        end

    else  % line prior
        % Build adjacency from sequential trial pairs (same as parent script)
        adjN_prior = zeros(nNums);
        for k = 1:(nTrialsPrior-1)
            a = nums_prior(k); b = nums_prior(k+1);
            if ~isnan(a) && ~isnan(b)
                ia = find(unique_nums == a, 1);
                ib = find(unique_nums == b, 1);
                if ~isempty(ia) && ~isempty(ib)
                    adjN_prior(ia,ib) = 1;
                    adjN_prior(ib,ia) = 1;
                end
            end
        end

        % Assign roles using the same degree-based logic as parent script
        roleN_prior = assign_roles_line(unique_nums, adjN_prior);

        % Find the two central nodes (role==3), ordered by first appearance
        central_indices = find(roleN_prior == 3);  % indices into unique_nums
        if numel(central_indices) < 2
            warning('Subject %s: fewer than 2 central nodes on line prior. Skipping.', sid);
            continue;
        end

        % Order by first appearance in prior trial list
        first_occ = nan(numel(central_indices), 1);
        for ci = 1:numel(central_indices)
            occ = find(nums_prior == unique_nums(central_indices(ci)), 1);
            if ~isempty(occ), first_occ(ci) = occ; end
        end
        [~, sort_order] = sort(first_occ);
        central_indices_sorted = central_indices(sort_order);

        centralA_prior = unique_nums(central_indices_sorted(1));
        centralB_prior = unique_nums(central_indices_sorted(2));
    end

    centralA_prior_num_all(iSj) = centralA_prior;
    centralB_prior_num_all(iSj) = centralB_prior;
    centralA_trans_num_all(iSj) = centralA_trans;
    centralB_trans_num_all(iSj) = centralB_trans;

    fprintf('  priorGraphType = %s\n', priorGraphType);
    fprintf('  Prior:    Central A = %d  |  Central B = %d\n', centralA_prior, centralB_prior);
    fprintf('  Transfer: Central A = %d  |  Central B = %d\n', centralA_trans, centralB_trans);

    %% ---- slot trial indices (1st and 2nd occurrence of each number) ----
    [slot1_prior, slot2_prior] = get_slot_indices(nums_prior, unique_nums);
    [slot1_trans, slot2_trans] = get_slot_indices(nums_trans, unique_nums);

    if any(isnan(slot1_prior)) || any(isnan(slot2_prior)) || ...
       any(isnan(slot1_trans)) || any(isnan(slot2_trans))
        warning('Subject %s: some numbers missing 1st or 2nd occurrence. Skipping.', sid);
        continue;
    end

    %% ---- design matrices ----
    % Numbers-only DMs for slot GLMs (nNums trials x nNums regressors per slot)
    X_nums_prior = build_num_dm(nums_prior, unique_nums, nTrialsPrior);
    X_nums_trans = build_num_dm(nums_trans, unique_nums, nTrialsTrans);

    %% ---- indices of central nodes in unique_nums ----
    iA_prior = find(unique_nums == centralA_prior, 1);
    iB_prior = find(unique_nums == centralB_prior, 1);
    iA_trans = find(unique_nums == centralA_trans, 1);
    iB_trans = find(unique_nums == centralB_trans, 1);

    %% ---- allocate output on first valid subject ----
    if isempty(SIMILARITY)
        SIMILARITY = nan(num_subjects, nT);
    end

    %% ---- timecourse loop ----
    sim_t = nan(1, nT);

    for t = 1:nT
        if mod(t, 50) == 0
            fprintf('  time %d/%d\n', t, nT);
        end

        dataP = squeeze(data_prior(:, t, :));   % sensors x trials
        dataT = squeeze(data_trans(:, t, :));

        % 4 slot GLMs → number betas [nSensors x nNums]
        bP1 = fit_slot_glm(dataP, X_nums_prior, slot1_prior, nSensors, nNums);
        bP2 = fit_slot_glm(dataP, X_nums_prior, slot2_prior, nSensors, nNums);
        bT1 = fit_slot_glm(dataT, X_nums_trans, slot1_trans, nSensors, nNums);
        bT2 = fit_slot_glm(dataT, X_nums_trans, slot2_trans, nSensors, nNums);

        % 4 L1 distances
        d1 = l1_dist(bP1(:, iA_prior), bT2(:, iA_trans));  % prior 1st vs trans 2nd, Central A
        d2 = l1_dist(bP2(:, iA_prior), bT1(:, iA_trans));  % prior 2nd vs trans 1st, Central A
        d3 = l1_dist(bP1(:, iB_prior), bT2(:, iB_trans));  % prior 1st vs trans 2nd, Central B
        d4 = l1_dist(bP2(:, iB_prior), bT1(:, iB_trans));  % prior 2nd vs trans 1st, Central B

        vals = [d1 d2 d3 d4];
        vals = vals(isfinite(vals));
        if numel(vals) >= 2
            sim_t(t) = nanmean(vals);
        end
    end

    SIMILARITY(iSj, :) = sim_t;
    valid_subject(iSj) = true;

    toc;
end

fprintf('\nDone computing subjects.\n');

%% ---- select valid subjects + save ----
subj_idx = find(valid_subject);

SIMILARITY_out         = SIMILARITY(subj_idx, :);
centralA_prior_num_out = centralA_prior_num_all(subj_idx);
centralB_prior_num_out = centralB_prior_num_all(subj_idx);
centralA_trans_num_out = centralA_trans_num_all(subj_idx);
centralB_trans_num_out = centralB_trans_num_all(subj_idx);
priorGraphType_out     = priorGraphType_all(subj_idx);

outname = fullfile(base_path, 'data', 'RSA', ...
    'rsa_central_node_presentation_similarity_L1_timecourses.mat');
save(outname, ...
    'SIMILARITY_out', 'subj_idx', 'valid_subject', ...
    'centralA_prior_num_out', 'centralB_prior_num_out', ...
    'centralA_trans_num_out', 'centralB_trans_num_out', ...
    'priorGraphType_out', ...
    'CENTRAL_A_STEPS', 'CENTRAL_B_STEPS', ...
    'SEQ_LEN_BRIDGE', 'ROLE_AT_STEP_BRIDGE', '-v7.3');

fprintf('Saved to:\n%s\n', outname);


%% =====================================================================
%% Helper functions
%% =====================================================================

function [letters, nums] = parse_labels(labels, nTrials)
% Parse label strings into letter IDs and numeric IDs.
    letters = cell(nTrials, 1);
    nums    = nan(nTrials, 1);
    for tt = 1:nTrials
        lab = labels{tt};
        if isstring(lab), lab = char(lab); end
        parts = strsplit(strtrim(lab), '/');
        left  = strtrim(parts{1});
        tokens = strsplit(left, '_');
        letters{tt} = tokens{1};
        tokN = regexp(left, '_(\d+)_set', 'tokens');
        if isempty(tokN), tokN = regexp(left, '_(\d+)_', 'tokens'); end
        if isempty(tokN) && numel(tokens) >= 2, tokN = {{tokens{2}}}; end
        if ~isempty(tokN), nums(tt) = str2double(tokN{1}{1}); end
    end
end


function central_num = identify_central_bridge(nums, steps, seqLen)
% Read the number at the given bridge-template steps from the first seqLen trials.
% Both step positions must contain the same number.
    central_num = NaN;
    if numel(nums) < seqLen
        warning('Fewer than %d trials — cannot identify central node from bridge template.', seqLen);
        return;
    end
    seq = nums(1:seqLen);
    node_at_steps = seq(steps);
    uniq = unique(node_at_steps(~isnan(node_at_steps)));
    if numel(uniq) ~= 1
        warning('Bridge template steps %s do not all contain the same number: %s', ...
            mat2str(steps), mat2str(node_at_steps'));
        return;
    end
    central_num = uniq(1);
end


function role = assign_roles_line(unique_nums, adj_line)
% Degree-based role assignment for a line graph.
% Replicates the 'line' case of assign_roles_line_or_bridge from parent script.
% role codes: 1=Boundary, 2=Intermediate, 3=Central
    nNums = numel(unique_nums);
    role  = nan(nNums, 1);
    if isempty(adj_line)
        warning('LINE role assignment: missing adjacency; returning NaNs.');
        return;
    end
    deg      = sum(adj_line, 2);
    boundary = find(deg == 1);

    intermediate = false(nNums, 1);
    for b = boundary(:)'
        intermediate = intermediate | (adj_line(:, b) > 0);
    end
    intermediate(boundary) = false;

    role(:) = 3;
    role(boundary)    = 1;
    role(intermediate) = 2;
    role(deg == 0)    = NaN;
end


function X = build_num_dm(nums, unique_nums, nTrials)
    nN = numel(unique_nums);
    X  = zeros(nTrials, nN);
    for tt = 1:nTrials
        if ~isnan(nums(tt))
            idx = find(unique_nums == nums(tt), 1);
            if ~isempty(idx), X(tt, idx) = 1; end
        end
    end
end


function [slot1_idx, slot2_idx] = get_slot_indices(nums, unique_nums)
% For each number, find the trial index of its 1st and 2nd occurrence.
% Returns [nNums x 1] vectors; NaN if fewer than 2 occurrences.
    nN = numel(unique_nums);
    slot1_idx = nan(nN, 1);
    slot2_idx = nan(nN, 1);
    for k = 1:nN
        occ = find(nums == unique_nums(k));
        if numel(occ) >= 1, slot1_idx(k) = occ(1); end
        if numel(occ) >= 2, slot2_idx(k) = occ(2); end
    end
end


function betas_nums = fit_slot_glm(data_st, X_nums, slot_idx, nSensors, nNums)
% Fit numbers-only GLM on the subset of trials given by slot_idx.
% Returns [nSensors x nNums] number betas (NaN where fit failed).
%
%   data_st  : [nSensors x nTrials]
%   X_nums   : [nTrials x nNums]  — numbers-only design matrix
%   slot_idx : [nNums x 1]        — trial indices for this slot (one per number)
%
% Each slot has exactly nNums trials and nNums regressors (exactly determined).
% Betas are estimated via pinv; sensor responses are z-scored before fitting.

    betas_nums = nan(nSensors, nNums);

    row_idx = slot_idx(~isnan(slot_idx));
    if numel(row_idx) < 1, return; end

    Xsub = X_nums(row_idx, :);

    for ch = 1:nSensors
        Y     = data_st(ch, row_idx)';
        valid = isfinite(Y);

        % Drop columns whose sole trial is NaN (re-derive col_ok on valid rows)
        Xvalid = Xsub(valid, :);
        col_ok = any(Xvalid ~= 0, 1);
        if sum(col_ok) < 1, continue; end

        Yv = Y(valid);
        Xv = Xvalid(:, col_ok);

        % Need at least as many valid trials as active regressors
        if numel(Yv) < sum(col_ok), continue; end

        sd = std(Yv);
        if sd == 0 || ~isfinite(sd), continue; end
        Yv = (Yv - mean(Yv)) ./ sd;

        b_red = pinv(Xv) * Yv;

        % Map reduced betas back to full nNums column space
        b_full = nan(nNums, 1);
        b_full(col_ok) = b_red;

        betas_nums(ch, :) = b_full';
    end
end


function d = l1_dist(v1, v2)
% Mean absolute difference, NaN-robust.
    diff_vec = v1 - v2;
    ok = isfinite(diff_vec);
    if any(ok)
        d = mean(abs(diff_vec(ok)));
    else
        d = NaN;
    end
end