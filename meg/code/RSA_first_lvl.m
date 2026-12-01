% Representational Similarity Analysis (RSA) - first level GLM

clear all;
close all;
clc;

%prepare parfor loops
%parpool('Processes')

base_path = '../';
load([base_path '/data/' 'is.mat'])

%settings
num_pcs = 20; %number of desired PCs
iSj = 1;
start_subject = 1;
num_subjects = is.nSubj;%specify last subject/total number of subjects


localiser_names = {'loc1', 'loc2'};
num_localisers = length(localiser_names);
num_states = 20;
num_timepoints = 101;


RDM = nan(num_localisers, num_subjects, num_states, num_states, num_pcs, num_timepoints, 1); %rdm store

for which_localiser = 1:num_localisers

     for iSj = start_subject:num_subjects 

        tic
     
        %load data
        all_data = load([base_path '/data/raw/' is.fnSID{iSj} '_datasets']);
        
        if which_localiser == 1
            lcidata = all_data.data_loc_features_pre;
            condition_log = all_data.labels_features_pre;
        else
            lcidata = all_data.data_loc_features_post;
            condition_log = all_data.labels_features_post;
        end
        
        %change number of presented trials - two subjects had less trials
        if sum(is.fnSID{iSj} == '512') == 3 && which_localiser == 1
            subsetindex = find(~isnan(lcidata(1,1,:)));
            lcidata = lcidata(:,:,subsetindex);
            condition_log = condition_log(subsetindex,:);
        elseif sum(is.fnSID{iSj} == '548') == 3 && which_localiser == 1
            subsetindex = find(~isnan(lcidata(1,1,:)));
            lcidata = lcidata(:,:,subsetindex);
            condition_log = condition_log(subsetindex,:);            
        end
        
        %recode stimuli to numerical value
        allconds = {'A'; 'B'; 'C'; 'D'; '1'; '2'; '3'; '4'; '5'; '6'};
        clear labStim
        for k = 1:size(condition_log,1)
            if cell2mat(condition_log(k,2)) == 1
                labStim(k,1) = find(strcmp(condition_log(k,1),allconds)); 
            elseif cell2mat(condition_log(k,2)) == 2
                 labStim(k,1) = find(strcmp(condition_log(k,1),allconds)) + 10; 
            end
        end
        
        %% run PCA to denoise                
        clear lcidata_2D
        clear data_2D_standardized
        clear coeff
        clear explained
        clear lcidata_pca_tmp
        clear lcidata_pca
        
        %concatenate to make 2D matrix (sensors x [timepoints * trials])
        lcidata_2D = reshape(lcidata, size(lcidata,1), size(lcidata,2) * size(lcidata,3));

        %standardize/zscore data
        data_2D_standardized = zscore(lcidata_2D);
       
        % Perform PCA with the desired number of components
        [coeff, ~, ~, ~, explained, ~] = pca(data_2D_standardized, 'NumComponents', num_pcs);
        lcidata_pca_tmp = coeff';

        lcidata_pca = reshape(lcidata_pca_tmp, size(lcidata_pca_tmp,1), size(lcidata,2), size(lcidata,3));

        
        %% 1st level GLM 
        parfor iT = 1:size(lcidata_pca,2) % across all time points per epoch
%         for iT = 1:size(lcidata_pca,2) % across all time points per
%         epoch, for debugging

            % 1st level GLM on MEG data to identify stimulus-specific PCs. 
            %GLM on each PC and timepoint separately, averaging over trials
            % clear these variables every time slice
            reg_log = nan(size(lcidata_pca,1), num_states); % the log of regressors over all sensors (included and excluded) at this timeslice ((without intercept)
            rdm_log = nan(num_states,num_states,size(lcidata_pca,1));

            for iPC = 1:size(lcidata_pca,1) % PC index

                % reset for each PC
                X_stim = zeros(size(lcidata_pca,3),num_states); % [trials * stimID)
                Y = nan(size(lcidata_pca,3),1); % [trials * 1] = the specific PC*iT value for each trial

                % Y - identify correct iT slice for this sensor, over all trials
                Y(:,1) = squeeze(lcidata_pca(iPC, iT, :)); % have already cropped the lcidata, so can index from iT take into account the epoching from -200ms

                % the trial-by-trial regressor values (stim ID)
                for iTrial = 1:size(lcidata_pca,3)
                    X_stim(iTrial, labStim(iTrial)) = 1;
                end

                design_matrix = X_stim;

                this_weights = pinv(design_matrix)*Y;
                reg_log(iPC, :) = this_weights(1:num_states);
                
                %compute all pairwise absolute differences
                vector = reg_log(iPC, :);
                
                for i = 1:size(reg_log,2)
                    for j = 1:size(reg_log,2)
                        diff_value = abs(vector(i) - vector(j));
                        rdm_log(i,j,iPC) = diff_value;
                        rdm_log(j,i,iPC) = diff_value; % Since it's a symmetric matrix
                    end
                end

            end % end PCs

            RDM(which_localiser, iSj,:,:,:,iT, 1) = rdm_log; % [loc, sub, 20,20, PC_num, it, permNum] the resulting pairwise distances between multi-sensor patterns between each pair of conditions

        end % end iT loop
        
        disp(['sj' num2str(iSj) ' done']);

        toc
    end %end subject loop

    

end %end loop on localiser

%only select subset
RDM = RDM(:,start_subject:num_subjects,:,:,:,:);

save([base_path 'data/RSA/' 'rsa_within_PRE_POST_localizer_PCA_indiv_', num2str(num_pcs),'_PCs.mat'], 'RDM')% save, as long as only using single subject data

