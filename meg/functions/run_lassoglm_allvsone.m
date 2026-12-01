function [out_preds, out_betas, out_intercepts, decoder_names] = run_lassoglm_allvsone(full_train_data, full_train_labels, full_test_data, run_pred, lambda)
     
    fin_train_labels     = full_train_labels;
    unq_fin_train_labels = unique(fin_train_labels)';
    num_states           = length(unq_fin_train_labels);
    num_sensors          = size(full_train_data, 3);
    num_timepoints       = size(full_train_data, 2); 

    out_betas            = nan(num_states * (num_states - 1), size(unq_fin_train_labels,2)-1, num_timepoints, num_sensors);
    out_intercepts       = nan(num_states* (num_states - 1), size(unq_fin_train_labels,2)-1, num_timepoints);

    if run_pred
        out_preds        = nan(num_states * (num_states - 1), size(unq_fin_train_labels,2)-1, size(full_test_data, 1), num_timepoints);
    end

    
    % Set up matrix of decoders to be used/omitted
    combinations = [];
    decoder_names = {};
    counter = 1;
    for st = 1:numel(unq_fin_train_labels)
        for i = 1:numel(unq_fin_train_labels)
            if i ~= st
                excluded_state = unq_fin_train_labels{i};
                all_states = setdiff(unq_fin_train_labels, excluded_state);
                decoder_names(counter,1) = {unq_fin_train_labels{st}};
                decoder_names(counter,2) = {excluded_state};
            else
                all_states = [];
               	decoder_names(counter,1) = {'NaN'};
                decoder_names(counter,2) = {'NaN'};
            end
            combinations = [combinations all_states'];
     
            counter = counter + 1;
        end
    end
    nan_idx = strcmp(decoder_names(:,1), 'NaN');
    decoder_names(nan_idx,:) = [];
        
    for t = 1:num_timepoints          % decoder run for each timepoint
        fin_train_data     = squeeze(full_train_data(:, t, :)); % matrix [nTrainingTrials x nSensors] and  label vector [nTrainingTrials x 1] encoding 1-target, 0-everything else

        disp(t)
         
        for k = 1:size(combinations,2) % the decoder is run for each of the unique labels. inside the decoder, all positive examples (i.e. your target label) are set to 1, everything else is set to 0
            %omitting trials of one state per decoder training
            states_to_decode = combinations(:,k);
            
            curr_omission = setdiff(unq_fin_train_labels, states_to_decode);
            curr_omission_idx = find(strcmp(fin_train_labels, curr_omission));

            %remove current omission from labels and from data
            fin_train_labels_curr = fin_train_labels;
            fin_train_labels_curr(curr_omission_idx) = [];

%             ismember(curr_omission, unique(fin_train_labels_curr))

            fin_train_data_curr = fin_train_data;
            fin_train_data_curr(curr_omission_idx,:) = [];
            
            for st = 1:size(states_to_decode,1) 
                
                [out_betas(k, st, t, :), fitInfo] = lassoglm(squeeze(fin_train_data_curr), ...
                    any(strcmp(fin_train_labels_curr, states_to_decode(st)), 2), ...
                    'binomial', 'Alpha', 1, 'Lambda', lambda, 'Standardize', false);
                out_intercepts(k, st, t) = fitInfo.Intercept;
                
            end
    
            if run_pred %make predictions about labels of test data
               preds = 1./(1+exp(-(squeeze(full_test_data(:, t, :)) * squeeze(out_betas(k, :, t, :))' + squeeze(out_intercepts(k, :, t)))));
               out_preds(k, 1:length(states_to_decode), :, t) = preds';
            else
                out_preds = nan;
            end
        end
    end
    
end