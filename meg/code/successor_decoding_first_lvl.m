%% Perform first-level successor decoding analysis - ideally on computational cluster to parallelize jobs

function successor_decoding_first_lvl(iSj)
    
    base_path = '../';
    addpath([base_path '/functions'])

    %% settings
    rng(42) %for reproducibility

    load([base_path '/data/' 'is.mat'])
    
    % set up save name
    save_name = '_lasso_tbt_decoding_succ_state_transfer_learning_timepoints_allvsone_transfer_learning_set';
   
    tic
    if strcmp(is.fnSID{iSj}, '558') == 0 && strcmp(is.fnSID{iSj}, '553') == 0 %no main task data for these subjects
        
        %% load data and labels
        all_data = load([base_path '/data/raw/' is.fnSID{iSj} '_datasets']);
        
        %main task
        lcidata_main = all_data.data_main_trans;
        labStim_main_tmp = all_data.labels_main_trans;
        
        %truncate labels
        labStim_main = {};
        for k = 1:size(labStim_main_tmp,1)
            labStim_main{k,1} = labStim_main_tmp{k}(1:8);
        end
        
        %localizer
        lcidata_loc_features = all_data.data_loc_features_pre;
        labStim_features = all_data.labels_features_pre;
        
        %find stimulus set to be used (set 1 or set 2)
        if str2double(labStim_main{1}(end)) < 3 
           stim_set = 1;
        elseif str2double(labStim_main{1}(end)) >= 3
            stim_set = 2;
        end
        
        unique_features_idx = find(cell2mat(labStim_features(:,2)) == stim_set);
        lcidata_loc_features = lcidata_loc_features(:,:,unique_features_idx);
        labStim_features = labStim_features(unique_features_idx,1);

        
        %% get optimized parameters - train compound and feature decoders
        decoders_features_params = load([base_path '/data/opt_decoders_lasso_stim_set_' num2str(stim_set) '_PRE_decoder_1']);

        %scaling and permuting of localizer data, data should be [ntrials x ntimepoints x nsensors]
        lcidata_loc_features = permute(lcidata_loc_features, [3 2 1]);
        lcidata_loc_features = scaleFunc(lcidata_loc_features);

        %scaling/normalization and permuting of main task data
        scaled_lcidata_main = permute(lcidata_main, [3 2 1]);
        scaled_lcidata_main = scaleFunc(scaled_lcidata_main);

        %cut main task trials to same length as localizer task trials
        scaled_lcidata_main = scaled_lcidata_main(:,6:(151-45),:);

        %% run lasso regression - Features
        decoders_features = get_timepoint_decoders_allvsone(decoders_features_params, ...
                                                     str2double(is.fnSID{iSj}), ...
                                                     lcidata_loc_features, ...
                                                     labStim_features, ...
                                                     scaled_lcidata_main);

            
        out_labs_feature1_succ = [];
        out_labs_feature2_succ  = [];

        feature1_prediction_acc_succ = [];
        feature2_prediction_acc_succ = [];

            
        %% prepare labels

        %find indices of decoders of the successor state, decoders excluding the current
        %state 
        for j = 1:size(scaled_lcidata_main,1)-1
            %features
            %find decoder group - feature 1
            out_labs_feature1_succ(j,1) = find(strcmp(decoders_features.decoder_names(:,1), labStim_main{j+1}(1)) & ...
                                               strcmp(decoders_features.decoder_names(:,2), labStim_main{j}(1)));
            %find specific stimulus decoder in that group                               
            decoder_idx_1 = setdiff(decoders_features.stim_names, decoders_features.decoder_names(out_labs_feature1_succ(j,1),2));
            out_labs_feature1_succ(j,2) = find(strcmp(decoder_idx_1, labStim_main{j+1}(1)));                          

            %find decoder group - feature 2
            out_labs_feature2_succ(j,1) = find(strcmp(decoders_features.decoder_names(:,1), labStim_main{j+1}(3)) & ...
                                               strcmp(decoders_features.decoder_names(:,2), labStim_main{j}(3)));          
            %find specific stimulus decoder in that group                               
            decoder_idx2 = setdiff(decoders_features.stim_names, decoders_features.decoder_names(out_labs_feature2_succ(j,1),2));
            out_labs_feature2_succ(j,2) = find(strcmp(decoder_idx2, labStim_main{j+1}(3)));            
        end
                
            
        %% compute decoding accuracy
        %successor state
        for k = 1:size(out_labs_feature1_succ,1)
            %predicted prob for successor stimulus
            feature1_prediction_acc_succ(k,:) = squeeze(decoders_features.out_preds(out_labs_feature1_succ(k,1),out_labs_feature1_succ(k,2),k,:));
            feature2_prediction_acc_succ(k,:) = squeeze(decoders_features.out_preds(out_labs_feature2_succ(k,1),out_labs_feature2_succ(k,2),k,:));

        end

            %% save prediction data
            save([base_path '/data/Successor_decoding/', is.fnSID{iSj}, save_name], ...
                  'feature1_prediction_acc_succ', ...
                  'feature2_prediction_acc_succ', 'decoders_features');
    end   
            
        disp(['sj' num2str(iSj) ' done']);
        
        toc
end 

