function [clusters, p_values, t_sums, permutation_distribution] = cluster_perm_ttest(data, n_perm, alpha, two_sided)
    % Custom One-Sample Cluster-Based Permutation Test
    % 
    % Inputs:
    %   data: subjects x timepoints matrix (e.g., 49 x 101)
    %   n_perm: number of permutations (e.g., 1000)
    %   alpha: threshold for cluster formation (e.g., 0.05)
    %   two_sided: whether to run a two-tailed test (true/false)
    % 
    % Outputs:
    %   clusters: indices of significant clusters
    %   p_values: p-values for each cluster
    %   t_sums: observed cluster-level statistics
    %   permutation_distribution: distribution of cluster-level statistics

    [n_subj, n_time] = size(data);
    
    % Step 1: Compute Observed t-Values
    [~, p_vals, ~, stats] = ttest(data, 0, 'Alpha', alpha);
    t_vals = stats.tstat;

    % Step 2: Identify Clusters
    t_threshold = tinv(1 - alpha, n_subj - 1);  % Compute critical t-value
    if two_sided
        cluster_mask = abs(t_vals) > t_threshold;
    else
        cluster_mask = t_vals > t_threshold;
    end
    
    CC = bwconncomp(cluster_mask);  % Find clusters
    t_sums = zeros(CC.NumObjects, 1);
    
    for i = 1:CC.NumObjects
        t_sums(i) = sum(t_vals(CC.PixelIdxList{i}));  % Sum t-values within each cluster
    end

    % Step 3: Permutation Testing
    permutation_distribution = zeros(n_perm, 1);
    
    for p = 1:n_perm
        flip_signs = (randi([0, 1], n_subj, 1) * 2 - 1);  % Randomly flip signs
        perm_data = bsxfun(@times, data, flip_signs);
        
        % Compute permuted t-values
        [~, ~, ~, perm_stats] = ttest(perm_data, 0);
        perm_t_vals = perm_stats.tstat;
        
        % Identify clusters in permuted data
        if two_sided
            perm_cluster_mask = abs(perm_t_vals) > t_threshold;
        else
            perm_cluster_mask = perm_t_vals > t_threshold;
        end
        perm_CC = bwconncomp(perm_cluster_mask);
        
        % Compute max cluster sum for this permutation
        perm_t_sums = zeros(perm_CC.NumObjects, 1);
        for i = 1:perm_CC.NumObjects
            perm_t_sums(i) = sum(perm_t_vals(perm_CC.PixelIdxList{i}));
        end
        
        if ~isempty(perm_t_sums)
            permutation_distribution(p) = max(abs(perm_t_sums));  % Store max T-Sum
        end
    end

    % Step 4: Compute p-values for observed clusters
    p_values = zeros(length(t_sums), 1);
    for i = 1:length(t_sums)
        p_values(i) = mean(abs(permutation_distribution) >= abs(t_sums(i)));  % Compare to null distribution
    end

    % Store significant clusters
    clusters = cell(length(t_sums), 1);
    for i = 1:length(t_sums)
        clusters{i} = CC.PixelIdxList{i};
    end
end