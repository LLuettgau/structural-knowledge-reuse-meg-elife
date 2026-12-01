function decoders = get_timepoint_decoders_allvsone(decoders_params, subID, train_data, train_labels, test_data)

        %get individual optimal lambda
        opt_lambda = decoders_params.opt_params(:,[1 2]);
        indiv_lambda = opt_lambda(opt_lambda(:,1) == subID,2);

        %% run cv lasso regression
        %function to train and test CV decoders 
        [out_preds, out_betas, out_intercepts, decoder_names] = ...
            run_lassoglm_allvsone(train_data, train_labels, test_data, 1, indiv_lambda);

        % save into 'decoders' structure 
        decoders.betas = out_betas;
        decoders.intercepts = out_intercepts;
        decoders.out_preds = out_preds;
        decoders.stim_names = unique(train_labels);
        decoders.decoder_names = decoder_names;
end

