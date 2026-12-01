% Cross-set structural RSA timecourses for localiser data (set1 vs set2),
% using structural roles/bins derived from the LEARNING task graphs.
%
% Localiser:
%   - 20 conditions = 10 identities (A,B,C,D,1..6) x 2 sets (set1,set2)
%   - compute sensorwise GLM betas per timepoint (20 betas per sensor)
%   - compute cross-set L1 distances:
%       Letters: 4x4 (set1 A-D vs set2 A-D)
%       Numbers: 6x6 (set1 1-6 vs set2 1-6)
%   - summarise within/between/delta based on structural role/bins:
%       within  = mean distances where role_prior(i) == role_transfer(j)
%       between = mean distances where role_prior(i) ~= role_transfer(j)
%       delta   = between - within
%
% Learning graphs by group (from subject numeric id parity):
%   Even group: prior 4-line + 6-bridge, transfer 4-cycle + 6-bridge
%   Odd group:  prior 4-cycle + 6-line,   transfer 4-cycle + 6-bridge
%
% Structural definitions:
%   - Line roles from inferred adjacency (degree-based roles)
%       4-line: boundary vs central(=non-boundary)
%       6-line: boundary vs intermediate vs central
%   - Cycle(4): bin by graph-distance to START node (0,1,2), start = first visited letter in that phase
%              (graph distances computed on inferred adjacency)
%   - Bridge(6): template-vote roles using first 8 valid numbers in that phase:
%       ROLE_AT_STEP_BRIDGE = [3 2 1 3 3 2 1 3]  % C I B C C I B C
%       vote across steps where a node appears, tie-break C > I > B
%
% Outputs (saved once):
%   WITHIN_L(localiser,subj,time), BETWEEN_L(...), DELTA_L(...)
%   WITHIN_N(localiser,subj,time), BETWEEN_N(...), DELTA_N(...)
%   role4_prior_all, role4_trans_all, role6_prior_all, role6_trans_all
% ------------------------------------------------------------

clear; close all; clc;

base_path = '../';
load(fullfile(base_path,'data','is.mat')); % expects is.fnSID and is.nSubj

outdir = fullfile(base_path,'data','RSA');
if ~exist(outdir,'dir'), mkdir(outdir); end

% ---------------- options ----------------
localiser_names = {'loc1','loc2'};  % loc1=pre, loc2=post (as in your code)
num_localisers = numel(localiser_names);

MIN_VALID_TRIALS_MARGIN = 1;        % require >= (nRegressors + margin) valid trials
PAIRCOUNT_MATCH = true;             % match within/between counts via subsampling
nRep = 200;                         % repetitions for subsampling

% bridge template
SEQ_LEN_BRIDGE      = 8;
ROLE_AT_STEP_BRIDGE = [3 2 1 3 3 2 1 3]; % C I B C C I B C (1=B,2=I,3=C)

% distance metric for cross-set similarity
DIST_METRIC = "L1";                 % "L1" implemented

start_subject = 1;                  % apply after computation if desired
% ----------------------------------------

num_subjects = is.nSubj;

% Pre-allocate after we know nT
WITHIN_L  = [];
BETWEEN_L = [];
DELTA_L   = [];
WITHIN_N  = [];
BETWEEN_N = [];
DELTA_N   = [];

valid_subject = false(num_subjects,1);

% Bookkeeping: roles per subject (for identity nodes, not trials)
role4_prior_all = nan(num_subjects,4);
role4_trans_all = nan(num_subjects,4);
role6_prior_all = nan(num_subjects,6);
role6_trans_all = nan(num_subjects,6);

prior4_type_all = strings(num_subjects,1);
prior6_type_all = strings(num_subjects,1);

for iSj = start_subject:num_subjects
    sid = is.fnSID{iSj};
    fprintf('\n=== Subject %s (%d/%d) ===\n', sid, iSj, num_subjects);
    tic;

    subjfile = fullfile(base_path,'data','raw',[sid '_datasets.mat']);
    if ~exist(subjfile,'file')
        warning('Missing %s — skipping', subjfile);
        continue;
    end

    S = load(subjfile);

    % ---------------------------
    % 1) LEARNING TASK: infer structural roles/bins for PRIOR and TRANSFER phases
    % ---------------------------
    if ~isfield(S,'labels_main_prior') || ~isfield(S,'labels_main_trans')
        warning('Missing labels_main_prior/trans in %s — skipping', subjfile);
        continue;
    end

    labels_prior = S.labels_main_prior;
    labels_trans = S.labels_main_trans;

    % Extract sequences from labels: letters (A-D) and numbers (1-6) per phase
    [letters_seq_prior, nums_seq_prior] = parse_main_labels_sequence(labels_prior);
    [letters_seq_trans, nums_seq_trans] = parse_main_labels_sequence(labels_trans);

    % Determine group from subject numeric id parity
    subnum = regexp(char(sid), '\d+', 'match');
    if isempty(subnum)
        error('Could not extract numeric subject ID from sid="%s"', sid);
    end
    subnum = str2double(subnum{end});
    isOdd = mod(subnum,2)==1;

    % Graph types by your spec
    if isOdd
        prior4_type = "cycle";
        prior6_type = "line";
    else
        prior4_type = "line";
        prior6_type = "bridge";
    end
    trans4_type = "cycle";
    trans6_type = "bridge";

    prior4_type_all(iSj) = prior4_type;
    prior6_type_all(iSj) = prior6_type;

    % Infer adjacency from sequences (robust; only uses valid entries)
    % Letters nodes are A,B,C,D -> indices 1..4
    letters_nodes = {'A','B','C','D'};
    [adj4_prior, start4_prior] = infer_adj_and_start_from_sequence(letters_seq_prior, letters_nodes);
    [adj4_trans, start4_trans] = infer_adj_and_start_from_sequence(letters_seq_trans, letters_nodes);

    % Numbers nodes are 1..6 -> indices 1..6
    num_nodes = 1:6;
    [adj6_prior, ~] = infer_adj_and_start_from_sequence(nums_seq_prior, num_nodes);
    [adj6_trans, ~] = infer_adj_and_start_from_sequence(nums_seq_trans, num_nodes);

    % Roles/bins for 4-state
    % role4_prior = assign_roles_4_from_inferred(prior4_type, adj4_prior, start4_prior);
    % role4_trans = assign_roles_4_from_inferred(trans4_type, adj4_trans, start4_trans);
    letters_nodes = {'A','B','C','D'};  % ensure in scope here
    
    role4_prior = assign_roles_4_from_inferred(prior4_type, adj4_prior, start4_prior, letters_seq_prior, letters_nodes);
    role4_trans = assign_roles_4_from_inferred(trans4_type, adj4_trans, start4_trans, letters_seq_trans, letters_nodes);

    % Roles for 6-state
    role6_prior = assign_roles_6_from_inferred(prior6_type, adj6_prior, nums_seq_prior, SEQ_LEN_BRIDGE, ROLE_AT_STEP_BRIDGE);
    role6_trans = assign_roles_6_from_inferred(trans6_type, adj6_trans, nums_seq_trans, SEQ_LEN_BRIDGE, ROLE_AT_STEP_BRIDGE);

    role4_prior_all(iSj,:) = role4_prior(:)';
    role4_trans_all(iSj,:) = role4_trans(:)';
    role6_prior_all(iSj,:) = role6_prior(:)';
    role6_trans_all(iSj,:) = role6_trans(:)';

    fprintf('Graph types: prior4=%s prior6=%s | trans4=%s trans6=%s\n', prior4_type, prior6_type, trans4_type, trans6_type);
    fprintf('4-state roles/bins PRIOR:    %s\n', mat2str(role4_prior'));
    fprintf('4-state roles/bins TRANSFER: %s\n', mat2str(role4_trans'));
    fprintf('6-state roles PRIOR:         %s\n', mat2str(role6_prior'));
    fprintf('6-state roles TRANSFER:      %s\n', mat2str(role6_trans'));

    % Build masks for cross-set comparisons (prior-set i vs transfer-set j)
    sameRole4 = (role4_prior(:) == role4_trans(:)');
    diffRole4 = (role4_prior(:) ~= role4_trans(:)');

    sameRole6 = (role6_prior(:) == role6_trans(:)');
    diffRole6 = (role6_prior(:) ~= role6_trans(:)');

    % Mask out NaN roles (if any)
    valid4 = (~isnan(role4_prior(:))) & (~isnan(role4_trans(:))');
    sameRole4 = sameRole4 & valid4;
    diffRole4 = diffRole4 & valid4;

    valid6 = (~isnan(role6_prior(:))) & (~isnan(role6_trans(:))');
    sameRole6 = sameRole6 & valid6;
    diffRole6 = diffRole6 & valid6;

    % ---------------------------
    % 2) LOCALISER: compute GLM betas and cross-set distances per timepoint
    % ---------------------------
    for which_localiser = 1:num_localisers

        % load localiser data for this run
        if which_localiser == 1
            if ~isfield(S,'data_loc_features_pre') || ~isfield(S,'labels_features_pre')
                warning('Missing loc1 vars in %s — skipping loc1 for this subject', subjfile);
                continue;
            end
            lcidata = S.data_loc_features_pre;       % sensors x time x trials
            condition_log = S.labels_features_pre;   % trials x 2 {stim, set}
        else
            if ~isfield(S,'data_loc_features_post') || ~isfield(S,'labels_features_post')
                warning('Missing loc2 vars in %s — skipping loc2 for this subject', subjfile);
                continue;
            end
            lcidata = S.data_loc_features_post;
            condition_log = S.labels_features_post;
        end

        [nSensors, nT, nTrials] = size(lcidata);

        % allocate output matrices once
        if isempty(WITHIN_L)
            WITHIN_L  = nan(num_localisers, num_subjects, nT);
            BETWEEN_L = nan(num_localisers, num_subjects, nT);
            DELTA_L   = nan(num_localisers, num_subjects, nT);

            WITHIN_N  = nan(num_localisers, num_subjects, nT);
            BETWEEN_N = nan(num_localisers, num_subjects, nT);
            DELTA_N   = nan(num_localisers, num_subjects, nT);
        end

        % recode trials to labStim20 in 1..20
        labStim20 = recode_localiser_labels_to_20(condition_log);

        % identity mapping inside 1..10:
        % 1..4 = A..D, 5..10 = 1..6
        % set2 adds +10
        nReg = 20;

        withinL  = nan(1,nT); betweenL = nan(1,nT); deltaL = nan(1,nT);
        withinN  = nan(1,nT); betweenN = nan(1,nT); deltaN = nan(1,nT);

        fprintf('  Localiser %s: computing timecourses (%d timepoints)...\n', localiser_names{which_localiser}, nT);

        for t = 1:nT
            if mod(t,50)==0, fprintf('   time %d/%d\n', t, nT); end

            dataT = squeeze(lcidata(:,t,:));  % sensors x trials

            % --- GLM betas: sensors x 20 ---
            betas = nan(nSensors, 20);

            for ch = 1:nSensors
                Y = dataT(ch,:)';
                valid = isfinite(Y) & isfinite(labStim20);

                if sum(valid) < (nReg + MIN_VALID_TRIALS_MARGIN)
                    continue;
                end

                Yv = Y(valid);
                sd = std(Yv);
                if sd==0 || ~isfinite(sd), continue; end
                Yv = (Yv - mean(Yv)) ./ sd;

                X = zeros(sum(valid), 20);
                labs = labStim20(valid);
                for ii = 1:numel(labs)
                    X(ii, labs(ii)) = 1;
                end

                b = pinv(X) * Yv;  % 20 x 1
                betas(ch,:) = b(:)';
            end

            % --- Cross-set L1 distances for letters (4x4) ---
            % set1 letters: 1..4 ; set2 letters: 11..14
            rdm4 = nan(4,4);
            for i = 1:4
                for j = 1:4
                    v = betas(:, i) - betas(:, 10 + j);
                    ok = isfinite(v);
                    if any(ok)
                        if DIST_METRIC == "L1"
                            rdm4(i,j) = mean(abs(v(ok)));
                        else
                            error('Unsupported DIST_METRIC');
                        end
                    end
                end
            end

            % --- Cross-set L1 distances for numbers (6x6) ---
            % set1 numbers: 5..10 ; set2 numbers: 15..20
            rdm6 = nan(6,6);
            for i = 1:6
                for j = 1:6
                    v = betas(:, 4+i) - betas(:, 14+j);
                    ok = isfinite(v);
                    if any(ok)
                        if DIST_METRIC == "L1"
                            rdm6(i,j) = mean(abs(v(ok)));
                        else
                            error('Unsupported DIST_METRIC');
                        end
                    end
                end
            end

            % --- Summaries using structural role/bin masks ---
            [withinL(t), betweenL(t), deltaL(t)] = summarise_within_between(rdm4, sameRole4, diffRole4, PAIRCOUNT_MATCH, nRep);
            [withinN(t), betweenN(t), deltaN(t)] = summarise_within_between(rdm6, sameRole6, diffRole6, PAIRCOUNT_MATCH, nRep);
        end

        WITHIN_L(which_localiser, iSj, :)  = withinL;
        BETWEEN_L(which_localiser, iSj, :) = betweenL;
        DELTA_L(which_localiser, iSj, :)   = deltaL;

        WITHIN_N(which_localiser, iSj, :)  = withinN;
        BETWEEN_N(which_localiser, iSj, :) = betweenN;
        DELTA_N(which_localiser, iSj, :)   = deltaN;
    end

    valid_subject(iSj) = true;
    toc;
end

fprintf('\nDone computing subjects.\n');

% keep subset + save once
subj_idx = start_subject:num_subjects;
subj_idx = subj_idx(valid_subject(subj_idx));

WITHIN_L  = WITHIN_L(:,subj_idx,:);
BETWEEN_L = BETWEEN_L(:,subj_idx,:);
DELTA_L   = DELTA_L(:,subj_idx,:);

WITHIN_N  = WITHIN_N(:,subj_idx,:);
BETWEEN_N = BETWEEN_N(:,subj_idx,:);
DELTA_N   = DELTA_N(:,subj_idx,:);

role4_prior_all = role4_prior_all(subj_idx,:);
role4_trans_all = role4_trans_all(subj_idx,:);
role6_prior_all = role6_prior_all(subj_idx,:);
role6_trans_all = role6_trans_all(subj_idx,:);

prior4_type_all = prior4_type_all(subj_idx);
prior6_type_all = prior6_type_all(subj_idx);

outname = fullfile(base_path,'data','RSA','rsa_localiser_crossset_structural_L1_timecourses_FULL.mat');
save(outname, ...
    'WITHIN_L','BETWEEN_L','DELTA_L','WITHIN_N','BETWEEN_N','DELTA_N', ...
    'subj_idx','valid_subject', ...
    'role4_prior_all','role4_trans_all','role6_prior_all','role6_trans_all', ...
    'prior4_type_all','prior6_type_all', ...
    'SEQ_LEN_BRIDGE','ROLE_AT_STEP_BRIDGE','PAIRCOUNT_MATCH','nRep','DIST_METRIC', ...
    '-v7.3');

fprintf('Saved timecourses to:\n%s\n', outname);

%% ===================== helper functions =====================

function [letters_seq, nums_seq] = parse_main_labels_sequence(labels)
% Parse labels_main_* (cell array, 1 per trial) into sequences:
%   letters_seq: cell array of strings {'A','B',...} length nTrials
%   nums_seq: numeric array length nTrials with values 1..6 or NaN
nTrials = numel(labels);
letters_seq = cell(nTrials,1);
nums_seq = nan(nTrials,1);

for tt = 1:nTrials
    lab = labels{tt};
    if isstring(lab), lab = char(lab); end

    % same parsing logic you used: left side of "left/right"
    parts = strsplit(strtrim(lab), '/');
    left  = strtrim(parts{1});

    tokens = strsplit(left, '_');
    letters_seq{tt} = tokens{1};

    tokN = regexp(left, '_(\d+)_set', 'tokens');
    if isempty(tokN), tokN = regexp(left, '_(\d+)_', 'tokens'); end
    if ~isempty(tokN)
        nums_seq(tt) = str2double(tokN{1}{1});
    end
end
end

function labStim20 = recode_localiser_labels_to_20(condition_log)
% condition_log: trials x 2, {stim, set} with stim in {'A','B','C','D','1'..'6'}, set in {1,2}
% output: labStim20 in 1..20 (10 identities x 2 sets), NaN if cannot decode.
allconds = {'A'; 'B'; 'C'; 'D'; '1'; '2'; '3'; '4'; '5'; '6'};
nTrials = size(condition_log,1);
labStim20 = nan(nTrials,1);

for k = 1:nTrials
    stim = condition_log{k,1};
    setid = condition_log{k,2};

    ii = find(strcmp(stim, allconds), 1);
    if isempty(ii), continue; end
    if ~ismember(setid, [1 2]), continue; end

    if setid == 1
        labStim20(k) = ii;
    else
        labStim20(k) = ii + 10;
    end
end
end

function [adj, startIdx] = infer_adj_and_start_from_sequence(seq, nodes)
% Infer undirected adjacency from consecutive transitions in seq.
% Also infer startIdx = first encountered node index (in nodes) for non-NaN entries.
%
% seq can be:
%   - cell array of chars/strings (letters)
%   - numeric vector (numbers)
%
% nodes can be:
%   - cellstr like {'A','B','C','D'}
%   - numeric vector like 1:6
%
% Returns:
%   adj: nNodes x nNodes (0/1)
%   startIdx: scalar node index (or NaN if none)

nNodes = numel(nodes);
adj = zeros(nNodes);
startIdx = NaN;

% ---------- start index ----------
if isnumeric(seq)
    for k = 1:numel(seq)
        if isfinite(seq(k))
            idx = find(nodes == seq(k), 1);
            if ~isempty(idx)
                startIdx = idx;
                break;
            end
        end
    end
else
    % assume cell array of chars/strings
    for k = 1:numel(seq)
        val = seq{k};
        if isstring(val), val = char(val); end
        if isempty(val), continue; end
        idx = find(strcmp(nodes, val), 1);
        if ~isempty(idx)
            startIdx = idx;
            break;
        end
    end
end

% ---------- adjacency ----------
if isnumeric(seq)
    for k = 1:(numel(seq)-1)
        a = seq(k); b = seq(k+1);
        if ~isfinite(a) || ~isfinite(b) || a==b, continue; end
        ia = find(nodes == a, 1);
        ib = find(nodes == b, 1);
        if isempty(ia) || isempty(ib), continue; end
        adj(ia,ib) = 1;
        adj(ib,ia) = 1;
    end
else
    for k = 1:(numel(seq)-1)
        a = seq{k}; b = seq{k+1};
        if isstring(a), a = char(a); end
        if isstring(b), b = char(b); end
        if isempty(a) || isempty(b), continue; end
        if strcmp(a,b), continue; end
        ia = find(strcmp(nodes, a), 1);
        ib = find(strcmp(nodes, b), 1);
        if isempty(ia) || isempty(ib), continue; end
        adj(ia,ib) = 1;
        adj(ib,ia) = 1;
    end
end
end


function role4 = assign_roles_4_from_inferred(graphType, adj4, startIdx, letters_seq, nodes)
% Matched 2-role definition for BOTH 4-line and 4-cycle:
%   boundary-like = positions {1,4}
%   central-like  = positions {2,3}
%
% We define positions using the *first-encounter order* of nodes in the phase:
%   order = [1st unique, 2nd unique, 3rd unique, 4th unique]
% Then:
%   role(order([1 4])) = 1 (boundary)
%   role(order([2 3])) = 2 (central)
%
% Inputs:
%   graphType: 'line' or 'cycle' (kept for sanity checks; not used for binning here)
%   adj4: inferred adjacency (optional sanity check)
%   startIdx: inferred start node index (optional sanity check)
%   letters_seq: cell array of node labels in time (e.g., {'A','B',...})
%   nodes: {'A','B','C','D'}

role4 = nan(4,1);

% --- sanity: must have a usable order ---
order = first_encounter_order(letters_seq, nodes);
if numel(order) ~= 4
    warning('4-%s: could not infer full 4-node order; returning NaNs.', char(graphType));
    return;
end

% --- 2-role assignment ---
role4(order([1 4])) = 1; % boundary-like
role4(order([2 3])) = 2; % central-like

end


function orderIdx = first_encounter_order(seq, nodes)
% Returns indices (1..4) of nodes in order of first appearance in seq.
% If any node never appears, returns fewer than 4 entries.

seen = false(numel(nodes),1);
orderIdx = [];

for k = 1:numel(seq)
    val = seq{k};
    if isstring(val), val = char(val); end
    if isempty(val), continue; end

    idx = find(strcmp(nodes, val), 1);
    if isempty(idx), continue; end

    if ~seen(idx)
        seen(idx) = true;
        orderIdx(end+1) = idx;
        if numel(orderIdx) == numel(nodes)
            return;
        end
    end
end
end




function role6 = assign_roles_6_from_inferred(graphType, adj6, nums_seq, seqLenBridge, roleAtStepBridge)
% Roles for 6-state:
%   line: boundary/intermediate/central from degree on inferred adjacency -> codes {1,2,3}
%   bridge: template voting using first seqLenBridge valid numbers in nums_seq
%           vote roles for each node, tie-break Central > Intermediate > Boundary
nNodes = 6;
role6 = nan(nNodes,1);

switch lower(char(graphType))
    case 'line'
        if isempty(adj6) || all(adj6(:)==0)
            warning('6-line: missing adjacency; returning NaNs.');
            return;
        end
        deg = sum(adj6,2);
        boundary = find(deg==1);

        intermediate = false(nNodes,1);
        for b = boundary(:)'
            intermediate = intermediate | (adj6(:,b) > 0);
        end
        intermediate(boundary) = false;

        role6(:) = 3;              % central
        role6(boundary) = 1;       % boundary
        role6(intermediate) = 2;   % intermediate
        role6(deg==0) = NaN;

    case 'bridge'
        % pull first seqLenBridge valid numbers
        seq = nums_seq(isfinite(nums_seq));
        if numel(seq) < seqLenBridge
            warning('6-bridge: fewer than %d valid numbers; returning NaNs.', seqLenBridge);
            return;
        end
        seq = seq(1:seqLenBridge);

        % map each step to node index 1..6
        seqIdxNode = nan(seqLenBridge,1);
        for k = 1:seqLenBridge
            val = seq(k);
            if isfinite(val) && val>=1 && val<=6
                seqIdxNode(k) = val;
            end
        end

        for node = 1:nNodes
            steps = find(seqIdxNode == node);
            if isempty(steps)
                role6(node) = NaN;
                continue;
            end
            rr = roleAtStepBridge(steps);

            cB = sum(rr==1);
            cI = sum(rr==2);
            cC = sum(rr==3);

            mx = max([cB cI cC]);
            tied = find([cB cI cC] == mx);

            % tie-break: Central > Intermediate > Boundary
            if any(tied==3)
                role6(node) = 3;
            elseif any(tied==2)
                role6(node) = 2;
            else
                role6(node) = 1;
            end
        end

    otherwise
        error('Unknown 6-state graphType: %s', char(graphType));
end
end

function dist = graph_distances(adj, startIdx)
% BFS shortest-path distances from startIdx on an undirected graph.
n = size(adj,1);
dist = inf(n,1);
dist(startIdx) = 0;

q = startIdx;
visited = false(n,1);
visited(startIdx) = true;

while ~isempty(q)
    v = q(1); q(1) = [];
    neigh = find(adj(v,:)>0);
    for u = neigh(:)'
        if ~visited(u)
            visited(u) = true;
            dist(u) = dist(v) + 1;
            q(end+1) = u; 
        end
    end
end

dist(~isfinite(dist)) = NaN;
end

function [within_hat, between_hat, delta_hat] = summarise_within_between(rdm, sameMask, diffMask, doMatch, nRep)
% Summarise within/between with optional pair-count matching (subsample between).
valsW = rdm(sameMask);
valsB = rdm(diffMask);

valsW = valsW(isfinite(valsW));
valsB = valsB(isfinite(valsB));

within_hat  = NaN;
between_hat = NaN;
delta_hat   = NaN;

nW = numel(valsW);
nB = numel(valsB);
if nW < 3 || nB < 3
    return;
end

mW = mean(valsW);

if ~doMatch
    mB = mean(valsB);
    within_hat = mW;
    between_hat = mB;
    delta_hat = mB - mW;
    return;
end

% pair-count matching
mBrep = nan(nRep,1);
if nB >= nW
    for r = 1:nRep
        idx = randperm(nB, nW);
        mBrep(r) = mean(valsB(idx));
    end
    mB = mean(mBrep);
else
    % fallback if between smaller
    mB = mean(valsB);
end

within_hat  = mW;
between_hat = mB;
delta_hat   = mB - mW;
end
