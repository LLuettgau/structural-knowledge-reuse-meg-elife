function [out_preds, out_betas, out_intercepts] = run_lassoglm_sample(full_train_data, full_train_labels, full_test_data, run_pred)

fin_train_labels     = full_train_labels;
unq_fin_train_labels = unique(fin_train_labels)';
num_states           = length(unq_fin_train_labels);
num_sensors          = size(full_train_data, 3);
num_timepoints       = size(full_train_data, 2);

out_betas            = nan(num_states, num_timepoints, num_sensors);
out_intercepts       = nan(num_states, num_timepoints);

if run_pred
    out_preds        = nan(length(unq_fin_train_labels), size(full_test_data, 1), num_timepoints);
end

for t = 1:num_timepoints
    fin_train_data     = squeeze(full_train_data(:, t, :));
    for st = unq_fin_train_labels
        [out_betas(st, t, :), fitInfo] = lassoglm(squeeze(fin_train_data), any(fin_train_labels == st, 2), 'binomial', 'Alpha', 1, 'Lambda', 0.006, 'Standardize', false);
        out_intercepts(st, t) = fitInfo.Intercept;
    end

    if run_pred
        preds = 1./(1+exp(-(squeeze(full_test_data(:, t, :))*squeeze(out_betas(:, t, :))' + squeeze(out_intercepts(:, t))')));
        out_preds(unq_fin_train_labels, :, t) = preds';
    else
        out_preds = nan;
    end
end

end