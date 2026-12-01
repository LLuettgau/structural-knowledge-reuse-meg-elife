% Define scenarios
effect_sizes = [0.2, 0.6]; % Small vs. large effect
sample_sizes = [20, 50]; % Small vs. large sample size
nTimepoints = 101;
nPermutations = 1000;
alpha = 0.05; % Significance level

figure;
scenario_idx = 1; % Counter for column positioning

% Loop through different effect sizes and sample sizes
for effect = effect_sizes
    for nSubjects = sample_sizes
        % Simulate data
        % rng(42 + scenario_idx); % Set different seeds for each scenario
        trueEffect = zeros(nTimepoints, 1);
        trueEffect(40:60) = effect; % Effect at timepoints 40-60

        % Generate noisy subject-level data
        data = randn(nSubjects, nTimepoints) + trueEffect';

        % Compute real t-values
        [~,~,~,stats] = ttest(data);
        t_real = stats.tstat;

        % Permutation testing (shuffling signs)
        t_perm = zeros(nPermutations, nTimepoints);
        for i = 1:nPermutations
            sign_flips = (randi([0,1], nSubjects, 1) * 2 - 1); % Random ±1 flips
            perm_data = data .* sign_flips;  
            [~,~,~,stats] = ttest(perm_data);
            t_perm(i, :) = stats.tstat;
        end

        % Max-Statistic Correction
        t_max_dist = max(abs(t_perm), [], 2);
        t_thresh_max = prctile(t_max_dist, 100*(1-alpha));
        sig_max = abs(t_real) > t_thresh_max;

        % Cluster-Based Correction
        t_thresh_uncorrected = tinv(1-alpha, nSubjects-1);  
        clusters = bwconncomp(abs(t_real) > t_thresh_uncorrected);
        cluster_stats = cellfun(@(x) sum(abs(t_real(x))), clusters.PixelIdxList);

        % Null distribution for cluster correction
        cluster_perm_stats = zeros(nPermutations,1);
        for i = 1:nPermutations
            clusters_perm = bwconncomp(abs(t_perm(i, :)) > t_thresh_uncorrected);
            if clusters_perm.NumObjects > 0
                cluster_perm_stats(i) = max(cellfun(@(x) sum(abs(t_perm(i, x))), clusters_perm.PixelIdxList));
            end
        end

        % Threshold for cluster correction
        cluster_thresh = prctile(cluster_perm_stats, 100*(1-alpha));
        sig_clusters = false(size(t_real));
        for i = 1:length(cluster_stats)
            if cluster_stats(i) > cluster_thresh
                sig_clusters(clusters.PixelIdxList{i}) = true;
            end
        end

        % Plot Results: Each scenario gets its own column
        subplot(3, 4, scenario_idx);
        plot(1:nTimepoints, t_real, 'k', 'LineWidth', 1.5); hold on;
        yline(t_thresh_max, '--r'); yline(-t_thresh_max, '--r');
        title(sprintf('Effect %.1f, n=%d', effect, nSubjects));
        ylabel('t-stat');
        if scenario_idx == 1
            legend('t-stat', 'Threshold');
        end

        subplot(3, 4, scenario_idx+4);
        plot(1:nTimepoints, sig_max, 'r', 'LineWidth', 2);
        title('Max-Stat Correction');
        ylabel('Significant?');
        ylim([0 1.5]);
        if scenario_idx == 1
            ylabel('Significant?');
            legend('Significant');
        end

        subplot(3, 4, scenario_idx+8);
        plot(1:nTimepoints, sig_clusters, 'b', 'LineWidth', 2);
        title('Cluster-Based Correction');
        ylabel('Significant?');
        ylim([0 1.5]);
        xlabel('Timepoints');
        if scenario_idx == 1
            ylabel('Significant?');
            legend('Significant');
        end

        scenario_idx = scenario_idx + 1;
    end
end

sgtitle('Permutation Test Comparison (Effect Size & Sample Size)');