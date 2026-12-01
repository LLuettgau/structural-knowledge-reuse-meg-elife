function [clusters, p_values, F_vals, permutation_distribution] = permutest_anova(trial_group_1, trial_group_2, p_threshold, num_permutations, num_clusters, condition)
% permutest_anova - Performs a permutation test for an interaction effect 
% using ANOVA F-values at each timepoint, shuffling only the condition labels
% (independent variable) and preserving the within-subject structure of the data.

% Input Validation (setting defaults):
if nargin < 5 || isempty(num_clusters)
    num_clusters = inf;
end
if nargin < 4 || isempty(num_permutations)
    num_permutations = 10^4;
end
if nargin < 3 || isempty(p_threshold)
    p_threshold = 0.05;
end

% Dimensions of the input data:
[num_data_points_x, num_data_points_y, num_trials_1] = size(trial_group_1);
[num_data_points_2_x, num_data_points_2_y, num_trials_2] = size(trial_group_2);

% % Ensure the data is of the correct dimensions
% if num_data_points_x ~= num_data_points_2_x || num_data_points_y ~= num_data_points_2_y
%     error('Data dimensions between groups must match');
% end

% F-statistic calculation per timepoint (assuming ANOVA across trials):
F_vals = zeros(num_data_points_x, 1);  % One F-value per timepoint

% Loop over each timepoint (t)
for t = 1:num_data_points_x    
    % Extract trial data for the current timepoint
    trial_data_1 = squeeze(trial_group_1(t, :, :));  % Trials for condition 1 at timepoint t
    trial_data_2 = squeeze(trial_group_2(t, :, :));  % Trials for condition 2 at timepoint t

    all_data = [sort(condition') ...
                       [trial_data_1(:,1); trial_data_2(:,1)] ...
                       [trial_data_1(:,2); trial_data_2(:,2)]];
            
    % Run the mixed ANOVA on the actual data
    [anova_tbl, ~] = simple_mixed_anova(all_data(:,2:3), all_data(:,1), {'Type'}, {'Condition'});
    
    % Store the F-value for the interaction effect
    F_vals(t) = anova_tbl.F(5);

end

fThreshold = finv(1 - p_threshold, length(unique(condition)) - 1, length(condition) - 1);  % Compute F-threshold

% Find clusters based on the observed F-values exceeding the threshold
CC = bwconncomp(F_vals > fThreshold, 4);  % Find clusters where F exceeds the threshold
cMapPrimary = zeros(size(F_vals));  % Initialize the cluster map
fSumPrimary = zeros(CC.NumObjects, 1);  % Initialize an array to store the sum of F-values for each cluster

for i = 1:CC.NumObjects
    cMapPrimary(CC.PixelIdxList{i}) = i;  % Assign cluster index to each pixel in the cluster
    fSumPrimary(i) = sum(F_vals(CC.PixelIdxList{i}));  % Sum of F-values within the cluster
end

% Sort clusters:
[~,fSumIdx] = sort(abs(fSumPrimary),'descend');
fSumPrimary = fSumPrimary(fSumIdx);


% RUN PERMUTATIONS
% Initialize permutation distribution for each timepoint:
permutation_distribution = zeros(num_permutations, 1);  % One value per permutation, per timepoint

% RUN PERMUTATIONS
for p = 1:num_permutations
    % Shuffle the condition labels across all timepoints:
    permuted_condition = condition(randperm(length(condition)));
    
    % Loop over each timepoint (t) to calculate F-values
    for t = 1:num_data_points_x    
        % Extract trial data for the current timepoint
        trial_data_1 = squeeze(trial_group_1(t, :, :));  % Trials for condition 1 at timepoint t
        trial_data_2 = squeeze(trial_group_2(t, :, :));  % Trials for condition 2 at timepoint t

        % Recombine permuted data for mixed ANOVA (with shuffled condition labels)
        permuted_all_data = [permuted_condition' ...
                             [trial_data_1(:,1); trial_data_2(:,1)] ...
                             [trial_data_1(:,2); trial_data_2(:,2)]];
        
        % Run the mixed ANOVA on permuted data (interaction effect)
        [permuted_anova_tbl, ~] = simple_mixed_anova(permuted_all_data(:, 2:3), permuted_all_data(:, 1), {'Type'}, {'Condition'});
        
        % Store the F-value for the interaction effect at timepoint t
        permuted_F_vals(p, t) = permuted_anova_tbl.F(5);  % Interaction term F-value at timepoint t
    end
end

% Now, find clusters in the **permuted F-values** for each timepoint
permutation_clusters = cell(num_permutations, 1);  % To store cluster information for each permutation

for p = 1:num_permutations
    % Get the F-value vector for the current permutation across timepoints:
    permuted_F_value_vector = permuted_F_vals(p, :); 
    
    % Find clusters in the permuted F-values (thresholded):
    CC = bwconncomp(permuted_F_value_vector > fThreshold, 4);  % Find clusters above threshold
    fSum = zeros(CC.NumObjects, 1);
    
    for i = 1:CC.NumObjects
        fSum(i) = sum(permuted_F_value_vector(CC.PixelIdxList{i}));  % Sum F-values within clusters
    end
   
    % Store the maximum F-sum for this permutation
    if isempty(fSum)
        permutation_distribution(p) = 0;
    else
        [~, idx] = max(abs(fSum));  % Find the largest cluster sum
        permutation_distribution(p) = fSum(idx);  % Store the largest cluster sum for this permutation
    end
end


% Compute p-values based on permutation distribution
p_values = zeros(length(fSumPrimary), 1);  % Store p-values for each cluster

for clustIdx = 1:length(fSumPrimary)
    % Two-sided test: check if the original cluster sum is greater than or equal to the permuted sums
    p_values(clustIdx) = sum(abs(permutation_distribution) >= abs(fSumPrimary(clustIdx))) / (num_permutations + 1);
    clusters{clustIdx} = find(cMapPrimary == fSumIdx(clustIdx));
end

% Return the regular arrays if only one cluster is requested
F_vals = fSumPrimary;
if num_clusters == 1
    clusters = cMapPrimary;
    permutation_distribution = permutation_distribution{1};
end

end