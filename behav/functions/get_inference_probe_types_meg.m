%extract correct answers for different inference probe types

function all_idx = get_inference_probe_types_meg(sched)

    %% inference probe types
    exp_probe_idx = find(strcmp(sched.display, 'transferProbeTrial'));
    inf_probe_idx = find(strcmp(sched.display, 'transferInferenceTrial'));
   
    all_exp_probes = unique(sched.Image(exp_probe_idx));
    all_inf_probes = unique(sched.Image(inf_probe_idx));
    
    novel_compounds = setdiff(all_inf_probes, all_exp_probes);
    known_compounds = intersect(all_exp_probes,all_inf_probes);
    
    from_novel_idx = [];
    to_novel_idx = [];
    from_known_idx = [];
    to_known_idx = [];

    for k = 1:size(novel_compounds,1)
        %from novel compound
        from_novel_idx_tmp = find(strcmp(novel_compounds(k), sched.Image(inf_probe_idx)));
        from_novel_idx = [from_novel_idx; from_novel_idx_tmp];

        %to novel compound
        to_novel_left_idx_tmp = find(strcmp(novel_compounds(k), sched.probeImageLeft(inf_probe_idx)));
        to_novel_right_idx_tmp = find(strcmp(novel_compounds(k), sched.probeImageRight(inf_probe_idx)));
        to_novel_idx = [to_novel_idx; to_novel_left_idx_tmp; to_novel_right_idx_tmp];

    end

    for j = 1:size(known_compounds,1)
        %from known compound
        from_known_idx_tmp = find(strcmp(known_compounds(j), sched.Image(inf_probe_idx)));
        from_known_idx = [from_known_idx; from_known_idx_tmp];

        %to known compound
        to_known_left_idx_tmp = find(strcmp(known_compounds(j), sched.probeImageLeft(inf_probe_idx)));
        to_known_right_idx_tmp = find(strcmp(known_compounds(j), sched.probeImageRight(inf_probe_idx)));
        to_known_idx = [to_known_idx; to_known_left_idx_tmp; to_known_right_idx_tmp];
    end

    from_novel_idx = sort(from_novel_idx);
    [gc,grps] = groupcounts(to_novel_idx);
    % sum(gc == 2)
    to_novel_idx = unique(to_novel_idx);
    
    from_known_idx = sort(from_known_idx);
    [gc,grps] = groupcounts(to_known_idx);
    to_known_idx = unique(to_known_idx);

    %find different trial indices
    novel_novel_idx = intersect(from_novel_idx, to_novel_idx);
    novel_known_idx = intersect(from_novel_idx, to_known_idx);
    
    known_novel_idx = intersect(from_known_idx, to_novel_idx);
    known_known_idx = intersect(from_known_idx, to_known_idx);

    probes_tmp = [sched.Image(inf_probe_idx) ...
                  sched.probeImageLeft(inf_probe_idx) ...
                  sched.probeImageRight(inf_probe_idx) ...
                  num2cell(sched.featureProbe(inf_probe_idx)) ...
                  num2cell(sched.InfTrialType(inf_probe_idx))];

    %all_6_graph_probes_idx = find(sched.featureProbe(inf_probe_idx) == 2);

    novel_novel_probes = probes_tmp(novel_novel_idx,:);
    novel_known_probes = probes_tmp(novel_known_idx,:);
    known_novel_probes = probes_tmp(known_novel_idx,:);
    known_known_probes = probes_tmp(known_known_idx,:);

    all_probes = [novel_novel_probes; ...
                  novel_known_probes; ...
                  known_novel_probes; ...
                  known_known_probes];
    
    % ismember(novel_novel_probes(:,1),novel_known_probes(:,1))
    % ismember(novel_novel_probes(:,1),known_novel_probes(:,1))
    % ismember(novel_novel_probes(:,1),known_known_probes(:,1))
    % 
    % ismember(known_novel_probes(:,1),novel_known_probes(:,1))
    % ismember(known_novel_probes(:,1),known_known_probes(:,1))
    % 
    % ismember(known_novel_probes(:,1),known_known_probes(:,1))


    %concatenate
    all_idx.novel_novel_idx = novel_novel_idx;
    all_idx.novel_known_idx = novel_known_idx;
    all_idx.known_novel_idx = known_novel_idx;
    all_idx.known_known_idx = known_known_idx;
    all_idx.all_probes = all_probes;
end