%% Second-level decoding of dynamical roles - Figure 5B

clc;
clear;
% close all;

base_path = '../';
addpath([base_path '/functions'])
addpath([base_path '/data/Dynamical_role_decoding/'])
addpath(genpath([base_path '/MatFunc/']))


load([base_path '/data/Dynamical_role_decoding/meg_decoding_results.mat'], 'accuracy_group1', 'accuracy_group2');

% Compute means and SEM for both groups
mean_group1 = nanmean(accuracy_group1, 1);
sem_group1 = nanstd(accuracy_group1,1) / sqrt(size(accuracy_group1, 1));

mean_group2 = mean(accuracy_group2, 1);
sem_group2 = std(accuracy_group2, 1) / sqrt(size(accuracy_group2, 1));

%% Run the permutation test
dependent_samples = 0;
p_threshold = 0.05;
num_permutations = 1000;
two_sided = true;
num_clusters = Inf;

accuracy_group1_perm = permute(accuracy_group1, [2, 1]); 
accuracy_group2_perm = permute(accuracy_group2, [2, 1]); 

[clusters, p_values, t_sums, permutation_distribution] = ...
permutest(accuracy_group2_perm, accuracy_group1_perm, dependent_samples, ...
          p_threshold, num_permutations, two_sided, num_clusters);

p_values

all_t_comp_perms = permutation_distribution;

sig_index = zeros(1, size(accuracy_group1, 2));

% Find indices of significant clusters
significant_clusters = find(p_values/2 < p_threshold);

% Iterate over each significant cluster and mark its indices
for i = 1:length(significant_clusters)
    cluster_idx = clusters{significant_clusters(i)};  % Get time indices of this cluster
    sig_index(cluster_idx) = 1;  % Mark these indices as significant
end


ylims = [0.30 0.38];

h = figure();
y_value_for_highlight= ylims(2)-.002;
green = [0 186 85]/255;

shadedErrorBar(1:size(accuracy_group1, 2), smooth(mean_group1,5), smooth(sem_group1,5), {'Color', green, 'LineWidth', 2},1);

hold on
shadedErrorBar(1:size(accuracy_group2, 2), smooth(mean_group2,5), smooth(sem_group2,5), {'-k', 'LineWidth', 2},1);

if sum(sig_index==1) ~= 0
    plot(find(sig_index==1),ylims(2)-.002,'k.','LineWidth',8)
end

xlim([1 size(sig_index,2)])
ylim(ylims);
xticks(linspace(1, 151, 13));
xticklabels([-0.25:0.125:-0.125 0 0.125:0.125:1.25]);
set(gca, 'TickDir', 'out', 'Box', 'off', 'FontSize', 30, 'FontWeight', 'normal');
set(gca, 'color', 'w');
set(findobj(gca,'type','line'),'linew',4);
yline(1/3, '-','LineWidth',3);
xline(26, ':','LineWidth',3);
box off
xlabel('Time relative to stimulus onset (sec)','FontSize', 40)
ylabel('Classification Accuracy','FontSize',40);


cd ../plots/

exportFileName = ['dynamical_role_decoding_clusterbased.png'];

exportWidth = 1600; % Specify the width in pixels
exportHeight = 800; % Specify the height in pixels
exportResolution = 600; % Specify the resolution in DPI (dots per inch)

% Resize the figure to the specified dimensions
fig = gcf;
fig.Position(3) = exportWidth;
fig.Position(4) = exportHeight;

% Export the graphics to a high-resolution PNG file
print(fig, exportFileName, '-dpng', ['-r', num2str(exportResolution)]);




