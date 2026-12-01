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

        sum_exp_var(iSj,which_localiser) = sum(explained(1:3));
        all_exp_var(:,iSj,which_localiser) = explained(1:20);

        
        disp(['sj' num2str(iSj) ' done']);

        toc
    end %end subject loop

    

end %end loop on localiser

