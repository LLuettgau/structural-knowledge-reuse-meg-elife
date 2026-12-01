%within-factor similarity - 4 factor
within_factor_four_RDM = zeros(size(RSA_diff,2),size(RSA_diff,2));
within_factor_four_RDM(four_state_prior_idx,four_state_trans_idx) = 1;
within_factor_four_RDM(four_state_trans_idx,four_state_prior_idx) = 1;

figure
subplot(2,1,1)
imagesc(within_factor_four_RDM, [0 1.1])
set(gca,'YTickLabel',[]);
set(gca,'XTickLabel',[]);
set(gca,'TickDir','out');
yticks([])
xticks([])
box off
set(gca, 'Color', 'w')

subtitle('4-state graph factor RDM','FontSize', 24)

%within-factor similarity - 6 factor 
within_factor_six_RDM = zeros(size(RSA_diff,2),size(RSA_diff,2));
within_factor_six_RDM(six_state_prior_idx,six_state_trans_idx) = 1;
within_factor_six_RDM(six_state_trans_idx,six_state_prior_idx) = 1;

subplot(2,1,2)
imagesc(within_factor_six_RDM, [0 1.1])
subtitle('6-state graph factor RDM','FontSize', 24)
set(gca,'YTickLabel',[]);
set(gca,'XTickLabel',[]);
set(gca,'TickDir','out');
yticks([])
xticks([])
box off
set(gca, 'Color', 'w')


colormap hot


%% =========================
% 4-state graph factor RDM
% (state identity mapping)
% =========================

within_factor_four_RDM = zeros(size(RSA_diff,2));

for s = 1:4
    p = four_state_prior_idx(s);
    t = four_state_trans_idx(s);

    within_factor_four_RDM(p,t) = 1;
    within_factor_four_RDM(t,p) = 1; % symmetric
end


%% =========================
% 6-state graph factor RDM
% (state identity mapping)
% =========================

within_factor_six_RDM = zeros(size(RSA_diff,2));

for s = 1:6
    p = six_state_prior_idx(s);
    t = six_state_trans_idx(s);

    within_factor_six_RDM(p,t) = 1;
    within_factor_six_RDM(t,p) = 1; % symmetric
end


%% =========================
% Plot
% =========================

figure

subplot(2,1,1)
imagesc(within_factor_four_RDM,[0 1.1])
subtitle('4-state graph factor RDM (state identity)','FontSize',24)
set(gca,'XTick',[],'YTick',[],'TickDir','out','Color','w')
box off

subplot(2,1,2)
imagesc(within_factor_six_RDM,[0 1.1])
subtitle('6-state graph factor RDM (state identity)','FontSize',24)
set(gca,'XTick',[],'YTick',[],'TickDir','out','Color','w')
box off

colormap hot



%within-factor similarity - 4 factor
within_factor_four_RDM = zeros(size(RSA_diff,2),size(RSA_diff,2)) - 0.5;
within_factor_four_RDM(four_state_prior_idx,four_state_trans_idx) = 0.5;
within_factor_four_RDM(four_state_trans_idx,four_state_prior_idx) = 0.5;

figure
subplot(2,2,1)
imagesc(within_factor_four_RDM)
ylabel('Across set','FontSize', 20)
subtitle('4-state graph factor RDM','FontSize', 20)

%within-factor similarity - 6 factor 
within_factor_six_RDM = zeros(size(RSA_diff,2),size(RSA_diff,2)) - 0.5;
within_factor_six_RDM(six_state_prior_idx,six_state_trans_idx) = 0.5;
within_factor_six_RDM(six_state_trans_idx,six_state_prior_idx) = 0.5;


subplot(2,2,2)
imagesc(within_factor_six_RDM)
subtitle('6-state graph factor RDM','FontSize', 20)


%across factor similarity/confusion - 4 factor - within sets
factor_confusion_prior_RDM = zeros(size(RSA_diff,2),size(RSA_diff,2)) - 0.5;
factor_confusion_prior_RDM(four_state_prior_idx,six_state_prior_idx) = 0.5;
factor_confusion_prior_RDM(six_state_prior_idx,four_state_prior_idx) = 0.5;




%across factor similarity/confusion - 4 factor - across sets
factor_confusion_four_RDM = zeros(size(RSA_diff,2),size(RSA_diff,2)) - 0.5;
factor_confusion_four_RDM(four_state_prior_idx,six_state_trans_idx) = 0.5;
factor_confusion_four_RDM(six_state_trans_idx,four_state_prior_idx) = 0.5;


subplot(2,2,3)
imagesc(factor_confusion_four_RDM)
ylabel('Across set conf','FontSize', 20)

%across factor similarity/confusion - 6 factor - across sets
factor_confusion_six_RDM = zeros(size(RSA_diff,2),size(RSA_diff,2)) - 0.5;
factor_confusion_six_RDM(six_state_prior_idx,four_state_trans_idx) = 0.5;
factor_confusion_six_RDM(four_state_trans_idx,six_state_prior_idx) = 0.5;


subplot(2,2,4)
imagesc(factor_confusion_six_RDM)


