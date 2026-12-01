%% Sensor-level RSA (GLM per sensor)
clear all; close all; clc;

base_path = '../';
load([base_path '/data/is.mat'])  % load subject info etc.

localiser_names = {'loc1','loc2'};
num_localisers = length(localiser_names);
num_states = 20;      % number of stimuli
num_timepoints = 101; % time points per trial

start_subject = 1;
num_subjects = is.nSubj;

multivariate_normalisation = 1; % pre-whiten sensor*condition betas
shrink_noise = 1;            % Ledoit-Wolf shrinkage for noise covariance

RDM = nan(num_localisers,num_subjects,num_states,num_states,num_timepoints);

%% Loop over localisers and subjects
for which_localiser = 1:num_localisers
    for iSj = start_subject:num_subjects
        disp(['Running Subject ' num2str(iSj) ', run: ' num2str(which_localiser)])
        tic
        
        % --- LOAD DATA ---
        all_data = load([base_path '/data/raw/' is.fnSID{iSj} '_datasets']);
        if which_localiser == 1
            lcidata = all_data.data_loc_features_pre;
            condition_log = all_data.labels_features_pre;
        else
            lcidata = all_data.data_loc_features_post;
            condition_log = all_data.labels_features_post;
        end
        
        % --- recode stimuli to numeric labels ---        
        allconds = {'A'; 'B'; 'C'; 'D'; '1'; '2'; '3'; '4'; '5'; '6'};
        for k = 1:size(condition_log,1)
            if cell2mat(condition_log(k,2)) == 1
                labStim(k,1) = find(strcmp(condition_log(k,1),allconds)); 
            elseif cell2mat(condition_log(k,2)) == 2
                labStim(k,1) = find(strcmp(condition_log(k,1),allconds)) + 10; 
            end
        end

        % % --- optional baseline correction ---
        % if baseline_correct
        %     lcidata = lcidata - mean(lcidata(:,1:20,:),2); % e.g., -200:0ms baseline
        % end
        
        % % --- sensor-level GLM ---
        % for iT = 1:size(lcidata,2)
        %     reg_log = nan(size(lcidata,1),num_states);    % sensor x condition
        %     res_log = nan(size(lcidata,1),size(lcidata,3)); % sensor x trials
        % 
        %     for iSensor = 1:size(lcidata,1)
        %         Y = squeeze(lcidata(iSensor,iT,:));   % trials x 1
        %         Y = zscore(Y);                        % normalize across trials
        % 
        %         % design matrix
        %         X = zeros(length(Y),num_states);
        %         for t = 1:length(Y)
        %             X(t,labStim(t)) = 1;
        %         end
        % 
        %         beta = pinv(X)*Y;
        %         reg_log(iSensor,:) = beta;
        % 
        %         if multivariate_normalisation
        %             res_log(iSensor,:) = Y - X*beta;
        %         end
        %     end
        % 
        %     % --- optional multivariate noise normalisation ---
        %     if multivariate_normalisation
        %         trialByChanResid = res_log';
        %         if shrink_noise
        %             noiseCov = covCor(trialByChanResid);  % Ledoit-Wolf shrinkage
        %         else
        %             noiseCov = cov(trialByChanResid);
        %         end
        %         % norm_reg_log = reg_log * noiseCov^(-0.5); % pre-whiten
        %         norm_reg_log = noiseCov^(-0.5) * reg_log;
        % 
        %     else
        %         norm_reg_log = reg_log;
        %     end
        % 
        %     % --- compute RDM (1 - Pearson correlation) ---
        %     % RDM(:,:, :, :, iT) = 1 - corr(norm_reg_log','type','Pearson'); % conditions x conditions
        %     rdm_log = 1 - corr(norm_reg_log, 'type', 'Pearson'); % conditions x conditions
        %     RDM(which_localiser, iSj, :, :, iT) = rdm_log; % cond x cond
        % 
        % end % timepoints

        % --- sensor-level GLM (aligned with long code) ---
        % for iT = 1:size(lcidata,2) % loop across timepoints
        % 
        %     % initialise matrices (sensor × condition / trial)
        %     reg_log = nan(size(lcidata,1), num_states);
        %     norm_reg_log = nan(size(lcidata,1), num_states);
        %     res_log = nan(size(lcidata,1), size(lcidata,3));
        %     rdm_log = nan(num_states, num_states);
        % 
        %     % --- first-level GLM on each sensor ---
        %     for iSensor = 1:size(lcidata,1)
        %         % dependent variable (trials × 1)
        %         Y = squeeze(lcidata(iSensor, iT, :));
        %         Y = zscore(Y); % normalize over trials
        % 
        %         % design matrix (trials × conditions)
        %         X = zeros(length(Y), num_states);
        %         for iTrial = 1:length(Y)
        %             X(iTrial, labStim(iTrial)) = 1; % same one-hot coding
        %         end
        % 
        %         % regression weights
        %         beta = pinv(X) * Y;
        %         reg_log(iSensor,:) = beta(1:num_states);
        % 
        %         % residuals (for noise normalization)
        %         if multivariate_normalisation
        %             res_log(iSensor,:) = Y - X * beta;
        %         end
        %     end
        % 
        %     % --- optional multivariate noise normalisation ---
        %     if multivariate_normalisation
        %         trialByChanResid = res_log'; % trials × sensors
        % 
        %         % compute noise covariance
        %         if shrink_noise
        %             noiseCov = covCor(trialByChanResid);
        %         else
        %             noiseCov = 1/size(trialByChanResid,1) * (trialByChanResid' * trialByChanResid);
        %         end
        % 
        %         % warn if not invertible
        %         if rank(noiseCov) < size(noiseCov,1)
        %             warning(['Noninvertible noise covariance at time ' num2str(iT)])
        %         end
        % 
        %         % prewhiten (same math as long code)
        %         % long code does: norm_reg_log(:,k) = reg_log(:,k)' * noiseCov^(-0.5);
        %         norm_reg_log = (reg_log' * noiseCov^(-0.5))'; % vectorized
        %     else
        %         norm_reg_log = reg_log;
        %     end
        % 
        %     % --- compute RDM (1 - Pearson correlation) ---
        %     if multivariate_normalisation
        %         rdm_log = 1 - corr(norm_reg_log(:,1:num_states), 'type','Pearson');
        %     else
        %         rdm_log = 1 - corr(reg_log(:,1:num_states), 'type','Pearson');
        %     end
        % 
        %     % --- store RDM ---
        %     RDM(which_localiser, iSj, :, :, iT) = rdm_log;
        % end % timepoints

        for iT = 1:size(lcidata,2)
        
            % --- first-level GLM ---
            reg_log = nan(size(lcidata,1), num_states);
            res_log = nan(size(lcidata,1), size(lcidata,3));
        
            for iSensor = 1:size(lcidata,1)
                Y = squeeze(lcidata(iSensor, iT, :));
                Y = zscore(Y);
        
                X = zeros(length(Y), num_states);
                for iTrial = 1:length(Y)
                    X(iTrial, labStim(iTrial)) = 1;
                end
        
                beta = pinv(X) * Y;
                reg_log(iSensor,:) = beta(1:num_states);
        
                if multivariate_normalisation
                    res_log(iSensor,:) = Y - X * beta;
                end
            end
        
            % --- handle zero-variance / NaN sensors ---
            if multivariate_normalisation
                zeroVarSensors = std(res_log,0,2)==0 | any(isnan(res_log),2);
                goodSensors = ~zeroVarSensors;
        
                res_log_clean = res_log(goodSensors,:);
                patterns = reg_log(goodSensors,:); % select only the same sensors
            else
                goodSensors = true(size(reg_log,1),1);
                res_log_clean = res_log;
                patterns = reg_log;
            end
        
            % --- noise covariance / Mahalanobis ---
            if multivariate_normalisation
                trialByChanResid = res_log_clean';
                if shrink_noise
                    noiseCov = covCor(trialByChanResid);
                else
                    noiseCov = cov(trialByChanResid);
                end

                epsilon = 1e-10;  % small regularization
                invCov = pinv(noiseCov + epsilon * eye(size(noiseCov)));
            else
                invCov = eye(size(patterns,1));
            end
        
            % --- compute RDM ---
            rdm_log = nan(num_states, num_states);
        
            % L1 distance (commented)
            for i = 1:num_states
                for j = i:num_states
                    diff_value = mean(abs(patterns(:,i) - patterns(:,j)));
                    rdm_log(i,j) = diff_value;
                    rdm_log(j,i) = diff_value;
                end
            end
        
            % % L2 distance (commented)
            % for i = 1:num_states
            %     for j = i:num_states
            %         diff_value = sqrt(mean((patterns(:,i) - patterns(:,j)).^2));
            %         rdm_log(i,j) = diff_value;
            %         rdm_log(j,i) = diff_value;
            %     end
            % end
        
            % % Mahalanobis distance
            % for i = 1:num_states
            %     for j = i:num_states
            %         diffVec = patterns(:,i) - patterns(:,j);  % now same length as invCov
            %         diff_value = sqrt(diffVec' * invCov * diffVec);
            % 
            %         rdm_log(i,j) = diff_value;
            %         rdm_log(j,i) = diff_value;
            %     end
            % end
        
            % --- store ---
            RDM(which_localiser, iSj, :, :, iT) = rdm_log;
        
        end



        toc
    end % subjects
end % localisers

% --- save results ---
% save([base_path '/data/RSA/sensor_level_RSA_noMVnorm.mat'],'RDM','is');
% save([base_path '/data/RSA/sensor_level_RSA_l1norm.mat'],'RDM','is');
% save([base_path '/data/RSA/sensor_level_RSA_euclidean.mat'],'RDM','is');
save([base_path '/data/RSA/sensor_level_RSA_mahalanobis.mat'],'RDM','is');

