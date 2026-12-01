function [full_train_data, full_train_labels] = prepare_resampled_data_sample(full_train_labels, full_train_data, num_states, upsample_or_downsample)

    full_train_data_tmp = full_train_data; 
    full_train_labels_tmp = full_train_labels;     
    unq_train_labels_sample = unique(full_train_labels_tmp)'; 
    lab_counts = nan(1, num_states-1);
    
    for unq = unq_train_labels_sample
        if ~isnan(unq)
            lab_counts(unq) = sum(any(full_train_labels_tmp == unq, 2)); 
        end
    end
    
    if upsample_or_downsample == 1 
        [maxLab, ~]    = max(lab_counts);
        tr_upsampled = 0;
        upsample_indices = {};
        to_upsample = find(lab_counts ~= maxLab);
    
        for e = to_upsample 
            rel_rows = find(any(full_train_labels == e, 2));
            upsample_indices{e} = rel_rows(randi(numel(rel_rows), 1, maxLab - lab_counts(e))); 
            tr_upsampled = tr_upsampled + maxLab - lab_counts(e);
        end
    
        tmp_train_lab = [];
        tmp_train_tr  = [];
    
        for e = 1:length(upsample_indices)
            tmp_train_lab = cat(1, tmp_train_lab, full_train_labels(upsample_indices{e}, :));
            tmp_train_tr  = cat(1, tmp_train_tr, full_train_data(upsample_indices{e}, :, :));
        end
    
        full_train_data   = cat(1, full_train_data, tmp_train_tr);
        full_train_labels = cat(1, full_train_labels, tmp_train_lab); %637
    
    elseif upsample_or_downsample == 2
                                       
        clear full_train_data
        clear full_train_labels 
        
        [minLab, ~]    = min(lab_counts);
        tr_upsampled        = 0;
        downsample_indices  = {};
    
        for e = 1:length(lab_counts) 
            rel_rows              = find(any(full_train_labels_tmp == e, 2));
            downsample_indices{e} = randsample(rel_rows, minLab);
            tr_upsampled          = tr_upsampled + minLab;
        end
    
        all_idx = [];
        for e = 1:length(downsample_indices)
            all_idx = [all_idx; downsample_indices{e}];
        end
        all_idx = sort(all_idx);
        
        full_train_data = full_train_data_tmp(all_idx, :, :);
        full_train_labels = full_train_labels_tmp(all_idx);
    
    else 
        ...
    end

end