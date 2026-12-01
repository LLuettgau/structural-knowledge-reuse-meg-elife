%% First level decoding of dynamical role analysis - reuqires the preprocessed data files, available upon request, lennart.luettgau@gmail.com
% NOTE: this script requires the restricted raw/preprocessed MEG data (see README)
% and an internal environment-setup step (meg_initialize.m) that is not included
% in this public release, since it only configures lab-internal OSL/SPM paths.
% Set up your own OSL/SPM installation and the 'is' struct before running this.

clc; clear all; close all;

addpath '/Users/nanchen/Documents/osl'

meg_initialize

run_pred = 1;
iSj = is.nSubj;
start_sub = 1;
n_subjects = 50;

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

%specify for prior learning
GoodChannel_prior = nan(is.nSubj,is.numChan,length(find(strcmp(is.MEGruns{iSj},'main_prior'))));
num_trial_prior = nan(is.nSubj, length(find(strcmp(is.MEGruns{iSj},'main_prior'))));
num_tpts_prior = nan(is.nSubj, length(find(strcmp(is.MEGruns{iSj},'main_prior'))));

%specify for transfer learning
GoodChannel_trans = nan(is.nSubj,is.numChan,length(find(strcmp(is.MEGruns{iSj},'main_trans'))));
num_trial_trans = nan(is.nSubj, length(find(strcmp(is.MEGruns{iSj},'main_trans'))));
num_tpts_trans = nan(is.nSubj, length(find(strcmp(is.MEGruns{iSj},'main_trans'))));


rng(101)


%% Find good channels for both prior learning and transfer learning

% Find Good Channels in prior learning
for iSj = start_sub:n_subjects

    all_sess_prior = find(strcmp(is.MEGruns{iSj},'main_prior'));

    for isession = 1:length(all_sess_prior)
        tempdir = [is.OPTPath is.fnSID{iSj} filesep num2str(all_sess_prior(isession),'%02d') '.ds/highpass_' num2str(is.highpass) '.opt'];
        load(fullfile(tempdir, 'opt.mat'));

        if isempty (opt.results.spm_files_epoched{1,1})
            SessionMEG_1 = spm_eeg_load(fullfile(tempdir,[opt.results.spm_files_basenames{1,1}]));
        else
            SessionMEG_1 = spm_eeg_load(fullfile(tempdir,[opt.results.spm_files_epoched_basenames{1,1}]));
        end

        chan_inds_1 = indchantype(SessionMEG_1,'meeg','GOOD');
        Channindex_1  = indchantype(SessionMEG_1,'meeg','ALL');
        [~,ind] = setdiff(Channindex_1,chan_inds_1);

        index_1 = ones(1,is.numChan);
        index_1(ind) = 0;
        GoodChannel_prior(iSj,:,isession) = index_1;
        clear opt;

        num_trial_prior(iSj, isession) = size(SessionMEG_1, 3);
        num_tpts_prior(iSj, isession) = size(SessionMEG_1, 2);
    end
end

% Find Good Channels in transfer learning
for iSj = start_sub:n_subjects

    all_sess_trans = find(strcmp(is.MEGruns{iSj},'main_trans'));

    for isession = 1:length(all_sess_trans)
        tempdir = [is.OPTPath is.fnSID{iSj} filesep num2str(all_sess_trans(isession),'%02d') '.ds/highpass_' num2str(is.highpass) '.opt'];
        load(fullfile(tempdir, 'opt.mat'));

        if isempty (opt.results.spm_files_epoched{1,1})
            SessionMEG_2 = spm_eeg_load(fullfile(tempdir,[opt.results.spm_files_basenames{1,1}]));
        else
            SessionMEG_2 = spm_eeg_load(fullfile(tempdir,[opt.results.spm_files_epoched_basenames{1,1}]));
        end

        chan_inds_2 = indchantype(SessionMEG_2,'meeg','GOOD');
        Channindex_2  = indchantype(SessionMEG_2,'meeg','ALL');
        [~,ind] = setdiff(Channindex_2,chan_inds_2);

        index_2 = ones(1,is.numChan);
        index_2(ind) = 0;
        GoodChannel_trans(iSj,:,isession) = index_2;
        clear opt;

        num_trial_trans(iSj, isession) = size(SessionMEG_2, 3);
        num_tpts_trans(iSj, isession) = size(SessionMEG_2, 2);

    end
end


participants_ID = str2double(participants);
Group2 = mod(participants_ID, 2) == 0;
colors_group1 = lines(sum(~Group2));
colors_group2 = lines(sum(Group2));
participantDir = [is.OPTPath];


%% run it for each participant
each_participant_matrix = struct();

figureCounter = 1;
figure(figureCounter);
hold on
subplotCounter = 1;
figureTitle = '';

colors = lines(n_subjects);

figure(11)
hold on

figure(12)
hold on
idx_group1=1;

figure(13)
hold on
idx_group2=1;

accuracy_all =[];
accuracy_all_cv =[];

accuracy_group1 = [];
accuracy_group2 = [];

participantCounter = 0;


for iSj = start_sub:n_subjects

    tic
    transitions_trans = [];
    transitions_prior = [];
    parti_dir = [is.OPTPath is.fnSID{iSj}];
    load(fullfile(tempdir, 'opt.mat'));

    participant = participants(iSj);


    is.all_markov = [];


    clear all_stim_onsets_idx
    clear temp_stim
    clear temp_stim_names
    clear unique_stim_names

    cd(is.behav_path);

    load(['markov_LOG_', is.fnSID{iSj},'.mat']);
    all_stim_onsets_main_idx = find(cell2mat(markov.trigger.stimulusnameMEGLog(:,4)) == 32);
    is.all_stim_onsets_main = markov.trigger.stimulusnameMEGLog(all_stim_onsets_main_idx,2:3);

    prior_num_trials = sum(num_trial_prior(1,:));

    all_stim_onsets_PRIOR_idx = all_stim_onsets_main_idx(1:prior_num_trials,:);
    is.all_stim_onsets_PRIOR = is.all_stim_onsets_main(1:prior_num_trials,:);

    all_stim_onsets_TRANSFER_idx = all_stim_onsets_main_idx(prior_num_trials+1:end,:);
    is.all_stim_onsets_TRANSFER = is.all_stim_onsets_main(prior_num_trials+1:end,:);

    cd([is.behav_path, filesep, 'all_data'])
    is.all_markov = load(['markov_LOG_All', is.fnSID{iSj},'.mat']);

    temp_stim_MAIN = is.all_stim_onsets_main;

    temp_stim_MAIN = strip(temp_stim_MAIN,'right','g');
    temp_stim_MAIN = strip(temp_stim_MAIN,'right','n');
    temp_stim_MAIN = strip(temp_stim_MAIN,'right','p');
    temp_stim_MAIN = strip(temp_stim_MAIN,'right','.');

    temp_stim_MAIN_ONLY = temp_stim_MAIN(1:end,1);
    temp_stim_PRIOR = temp_stim_MAIN(1:prior_num_trials,:);
    temp_stim_TRANSFER = temp_stim_MAIN(prior_num_trials+1: end,:);

    temp_stim_names_PRIOR = temp_stim_PRIOR(:,1);
    temp_stim_backg_images = temp_stim_MAIN(:,2);
    temp_stim_names_TRANSFER = temp_stim_TRANSFER(:,1);

    concatenated_matrix = [temp_stim_names_PRIOR; temp_stim_names_TRANSFER];


    %% Build matrix for every participant
    participant_matrix = cell(length(concatenated_matrix), 2);
    participant_matrix(:, 1) = concatenated_matrix;

    field_name = ['subject', participants{iSj}];
    each_participant_matrix.(field_name) = participant_matrix;
    

    participant_num = str2double(participants{iSj});

    cfg =[];
    cfg.participant_num = participant_num;
    cfg.temp_stim_MAIN_ONLY = temp_stim_MAIN_ONLY;
    cfg.prior_num_trials = prior_num_trials;


    [transitions,transitions_prior,transitions_trans] = labels2transition(cfg);

    transitions_cell = num2cell(transitions);
    participant_matrix(:, 2) = transitions_cell;

    each_participant_matrix.(field_name) = participant_matrix;

    third_col_array = [zeros(prior_num_trials, 1); ones(length(concatenated_matrix) - prior_num_trials, 1)];
    third_col_cell = num2cell(third_col_array);
    participant_matrix(:, 3) = third_col_cell;
    each_participant_matrix.(field_name) = participant_matrix;


    %% Find good trials for each run
    for phase = 1:2

        clear lciInd
        clear all_trls_trans
        clear all_trls_prior
        clear good_trls
        clear good_ind_prior
        clear good_ind_trans

        if phase == 1 % prior learning
            lciInd = find(ismember(is.MEGruns{iSj},'main_prior'));
            num_tpts = num_tpts_prior;

            temp_num_tpts = min(num_tpts(iSj, :));
            temp_num_trials = max([num_trial_trans(:); num_trial_prior(:)]);
            data_prior = nan(is.numChan, temp_num_tpts, temp_num_trials, length(lciInd));
            trialindex = zeros(temp_num_trials, length(lciInd)); %112*


            for ii = 1:length(lciInd)

                % load the epoched data
                dir_temp = [is.OPTPath is.fnSID{iSj} filesep num2str(lciInd(ii),'%02d') '.ds/highpass_' num2str(is.highpass) '.opt'];
                opt = load(fullfile(dir_temp, 'opt.mat'));
                opt = opt.opt;
                DLCI = spm_eeg_load(fullfile(dir_temp,[opt.results.spm_files_epoched_basenames{1,1}]));

                % load good channels:
                chan_MEG = indchantype(DLCI,'meeg');

                % get the stimulus name
                if ii == 1
                    stimulus_name_each_run = temp_stim_names_PRIOR(1:temp_num_trials);
                    backg_name_each_run = temp_stim_backg_images(1:temp_num_trials);
                elseif ii == 2
                    stimulus_name_each_run = temp_stim_names_PRIOR(temp_num_trials+1:224);
                    backg_name_each_run = temp_stim_backg_images(temp_num_trials+1:224);
                elseif ii == 3
                    stimulus_name_each_run = temp_stim_names_PRIOR(225:336);
                    backg_name_each_run = temp_stim_backg_images(225:336);
                elseif ii == 4
                    stimulus_name_each_run = temp_stim_names_PRIOR(337:432);
                    backg_name_each_run = temp_stim_backg_images(337:432);
                end

                full_name_each_run_prior = cell(numel(stimulus_name_each_run), 1);
                for nn = 1:numel(stimulus_name_each_run)
                    full_name_each_run_prior{nn} = [stimulus_name_each_run{nn} , ' / ', backg_name_each_run{nn}];
                end

                % use the stimulus name to sort out the trials
                all_trls_prior = (1:length(full_name_each_run_prior))';
                good_trls_prior = sort([DLCI.indtrial(full_name_each_run_prior(:), 'good')]).';
                good_ind_prior = ismember(all_trls_prior,good_trls_prior);
                good_ind_prior = all_trls_prior(good_ind_prior);

                trialindex_prior(good_ind_prior,ii)=1;

                cldata_prior = DLCI(chan_MEG,:,good_trls_prior);
                data_prior(:,:,good_ind_prior,ii) = cldata_prior;

            end


            clear Cleandata_prior
            clear Goodtrialindex_prior
            clear lcidata_prior


        else  %transfer learning
            lciInd = find(ismember(is.MEGruns{iSj},'main_trans'));
            num_tpts = num_tpts_trans;

            temp_num_tpts = min(num_tpts(iSj, :));
            temp_num_trials = max([num_trial_trans(:)]);
            data_trans = nan(is.numChan, temp_num_tpts, temp_num_trials, length(lciInd));
            trialindex_trans = zeros(temp_num_trials, length(lciInd));


            for ii = 1:length(lciInd)

                % load the epoched data
                dir_temp = [is.OPTPath is.fnSID{iSj} filesep num2str(lciInd(ii),'%02d') '.ds/highpass_' num2str(is.highpass) '.opt'];
                opt = load(fullfile(dir_temp, 'opt.mat'));
                opt = opt.opt;
                DLCI = spm_eeg_load(fullfile(dir_temp,[opt.results.spm_files_epoched_basenames{1,1}]));

                % get the stimulus name
                if ii == 1
                    stimulus_name_each_run_trans = temp_stim_names_TRANSFER(1:96);
                elseif ii == 2
                    stimulus_name_each_run_trans = temp_stim_names_TRANSFER(97:192);
                elseif ii == 3
                    stimulus_name_each_run_trans = temp_stim_names_TRANSFER(193:288);
                elseif ii == 4
                    stimulus_name_each_run_trans = temp_stim_names_TRANSFER(289:384);
                end

                all_trls_trans = (1:length(stimulus_name_each_run_trans))';
                good_trls_trans = sort([DLCI.indtrial(stimulus_name_each_run_trans(:), 'good')]).';

                good_ind_trans = ismember(all_trls_trans,good_trls_trans);
                good_ind_trans = all_trls_trans(good_ind_trans);

                trialindex_trans(good_ind_trans,ii)=1;

                cldata_trans = DLCI(chan_MEG,:,good_trls_trans);
                data_trans(:,:,good_ind_trans,ii)= cldata_trans;

            end

            clear Cleandata_trans
            clear Goodtrialindex_trans
            clear lcidata_trans

        end
    end

    if all(trialindex_trans(:)==0) || all(trialindex_prior(:)==0)
        disp(participant_num + " is excluded, no need to clean the data and decoding");
    else
        %% prior & transfer
        % prior
        Cleandata_prior = reshape(data_prior,[size(data_prior,1),size(data_prior,2),size(data_prior,3)*size(data_prior,4)]);
        Goodtrialindex_prior = reshape(trialindex_prior,[size(trialindex_prior,1)*size(trialindex_prior,2),1]);
        % trans
        Cleandata_trans = reshape(data_trans,[size(data_trans,1),size(data_trans,2),size(data_trans,3)*size(data_trans,4)]);
        Goodtrialindex_trans = reshape(trialindex_trans,[size(trialindex_trans,1)*size(trialindex_trans,2),1]);


        %% Select data
        clear subsetindex_prior
        clear subsetindex_trans

        subsetindex_prior = Goodtrialindex_prior;
        subsetindex_trans = Goodtrialindex_trans;

        Cleandata_subset_prior = Cleandata_prior(:,:,logical(subsetindex_prior));
        Cleandata_subset_trans = Cleandata_trans(:,:,logical(subsetindex_trans));

        sjchannel_prior = squeeze(GoodChannel_prior(iSj,:,:));
        sjchannel_trans = squeeze(GoodChannel_trans(iSj,:,:));

        goodchannindex_prior = nansum(sjchannel_prior') == length(all_sess_prior);
        goodchannindex_trans = nansum(sjchannel_trans') == length(all_sess_trans);
        goodchannindex_shared = find (goodchannindex_prior & goodchannindex_trans);

        lcidata_prior = Cleandata_subset_prior(logical(goodchannindex_shared),:,:);
        lcidata_trans = Cleandata_subset_trans(logical(goodchannindex_shared),:,:);

        trueData_PRIOR = permute(lcidata_prior, [3 2 1]);
        trueData_TRANSFER = permute(lcidata_trans, [3 2 1]);

        trueData_PRIOR = scaleFunc(trueData_PRIOR);
        trueData_TRANSFER = scaleFunc(trueData_TRANSFER);

        Cleandata_transitions_prior = transitions_prior(logical(subsetindex_prior),1);
        Cleandata_transitions_trans = transitions_trans(logical(subsetindex_trans),1);

        %% Decoding
        decoders = struct;

        clear test_tr
        clear train_tr

        train_tr(:,1) = 1:length(Cleandata_transitions_prior);
        full_train_labels = Cleandata_transitions_prior;
        full_train_data   = trueData_PRIOR;

        %test the transitions in the trans
        test_tr(:,1) = 1:length(Cleandata_transitions_trans);
        full_test_labels  = Cleandata_transitions_trans;
        full_test_data    = trueData_TRANSFER;

        %prepare decoder data set
        num_trials      = size(full_test_labels,1);
        num_timepoints  = size(full_test_data,2);
        num_sensors     = size(full_test_data,3);
        num_sensors_PRIOR = size(full_train_data,3);

        out_labs        = full_test_labels;
        out_preds       = nan(3, num_trials, num_timepoints);
        out_betas       = nan(3, 1, num_timepoints, num_sensors);
        out_intercepts  = nan(3, 1, num_timepoints);
        out_test_data   = full_test_data;

        % Save the decoders structure
        save([is.OutputDir 'decoders.mat'], 'decoders')

        %% L1-regularized logistic regression
        [full_train_data, full_train_labels] = ...
            prepare_resampled_data_sample(full_train_labels, full_train_data, size(unique(full_train_labels),1), 2);

        [out_preds(:, test_tr, :), out_betas(:, 1, :, :), out_intercepts(:, 1, :)] = ...
            run_lassoglm_sample(full_train_data, full_train_labels, full_test_data, run_pred);

        out_preds = out_preds(:, test_tr, :);

        % save into 'decoders' structure
        decoders.betas          = out_betas;
        decoders.intercepts     = out_intercepts;
        decoders.out_preds      = out_preds;
        decoders.out_test_labs  = out_labs;
        decoders.out_test_data  = out_test_data;

        
        %% save
        save([is.OutputDir 'decoder_factors_post_full50/' 'decoders_scaffolding_', is.fnSID{iSj}, '.mat'], 'decoders', 'is')
        toc;

        %% plot every four participants_main decoding
        if all(trialindex_trans(:)==0) || all(trialindex_prior(:)==0)
            disp(participant_num + " is excluded, no need to plot for figures (every 4 participant)");
        else
            participantCounter = participantCounter + 1;
            if mod(participantCounter-1,4) == 0 && participantCounter~=1
                figureCounter = figureCounter + 1;
                figure(figureCounter);
                figureTitle = [' Participants ' participants{iSj}];
                set(gcf,'Name', figureTitle);
            end


            figure(figureCounter);
            if mod(participantCounter-1,4) ~= 0
                figureTitle = [figureTitle,',', participants{iSj}];
                set(gcf,'Name', figureTitle);
            end


            cols = [];
            cols = parula(size(decoders.out_preds,1));
            avg_class_stim = [];
            avg_class_stim_incorr  = [];

            for i = 1:size(decoders.out_preds,1)

                avg_class_stim_incorr  = [];
                avg_class_stim(i,:) = nanmean(decoders.out_preds(i,decoders.out_test_labs == i,:),2);
                incorrect_labels = setdiff(1:size(decoders.out_preds,1), i);


                for k = 1:size(incorrect_labels,2)
                    avg_class_stim_incorr(incorrect_labels(k),:) = nanmean(decoders.out_preds(incorrect_labels(k),decoders.out_test_labs == i,:),2);
                end
                avg_class_stim_incorr(i,:) = NaN;

                subplot(4, 3, (mod(participantCounter-1,4))*3 + i)

                plot(smooth(avg_class_stim(i,:),10), 'Color', cols(i,:));


                hold on
                for k = incorrect_labels
                    plot(smooth(avg_class_stim_incorr(k,:),10), 'Color', cols(k,:));
                end

                title([participants{iSj}, '-correct transition ', num2str(i)], 'Color', cols(i,:), 'FontSize', 20);
                xlim([1 size(decoders.out_preds,3)]) % [1 151]
                xticks(linspace(1, size(decoders.out_preds,3), 13))
                xticklabels([-0.25:.125:-0.125 0 0.125:.125:1.25])
                set(gca, 'TickDir', 'out')
                set(gca, 'color', 'w')
                set(findobj(gca, 'type', 'line'),'linew',2)
                box off
                yline(1/size(decoders.out_preds,1), '-')
                xline(26, ':')
            end


            %% compute overall decoding accuracy for each participant; and plot them
            [~,max_class_stim] = max(decoders.out_preds,[],1);
            accuracy = nanmean(squeeze(max_class_stim) == decoders.out_test_labs);
            accuracy_all = [accuracy_all; accuracy];

            if mod(participant_num,2) == 0
                disp(participant_num + " is condition 2 participant")
                accuracy_group2 = [accuracy_group2; accuracy];
            else
                disp(participant_num+ " is condition 1 participant")
                accuracy_group1 = [accuracy_group1; accuracy];
            end

            figure(11)
            plot(accuracy', 'Color', colors(iSj,:))


            figure(12)
            if mod(iSj,2)~=0
                plot(accuracy', 'Color', colors_group1(idx_group1,:));
                idx_group1 = idx_group1+1;
            end


            figure(13)
            if mod(iSj,2)==0
                plot(accuracy', 'Color', colors_group2(idx_group2,:));
                idx_group2 = idx_group2+1;
            end
        end
    end
end






