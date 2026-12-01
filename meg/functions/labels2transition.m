function [transitions,transitions_prior,transitions_trans] = labels2transition(cfg)

participant_num = cfg.participant_num;
temp_stim_MAIN_ONLY = cfg.temp_stim_MAIN_ONLY;
prior_num_trials = cfg.prior_num_trials;


%% specify conditions
if mod(participant_num,2) == 0 
    disp(participant_num + "condition 2 is running in extracting transitions")
    values = [7 8 9 7 10 11 12 10];
    third_element_labels = cellfun(@(x) str2double(regexp(x, '(\d+)', 'match', 'once')), temp_stim_MAIN_ONLY);
    for kij = 1:8
        third_element_labels(kij:8:end) = values(kij);
    end

    % assign transitions based on values
    for kkk=1:length(third_element_labels)-1
        if third_element_labels(kkk) == 7 && third_element_labels(kkk+1) == 8
            transitions(kkk+1) = 2;
        elseif third_element_labels(kkk) == 8 && third_element_labels(kkk+1) == 9
            transitions(kkk+1) = 1;
        elseif third_element_labels(kkk) == 9 && third_element_labels(kkk+1) == 7
            transitions (kkk+1) = 2;
        elseif third_element_labels(kkk) == 7 && third_element_labels(kkk+1) == 10
            transitions (kkk+1) =3;
        elseif third_element_labels(kkk) == 10 && third_element_labels(kkk+1) == 11
            transitions(kkk+1) =2;
        elseif third_element_labels(kkk) == 11 && third_element_labels(kkk+1) == 12
            transitions(kkk+1) =1;
        elseif third_element_labels(kkk) == 12 && third_element_labels(kkk+1) == 10
            transitions(kkk+1) =2;
        elseif third_element_labels(kkk) == 10 && third_element_labels(kkk+1) == 7
            transitions(kkk+1) =3;
        end
    end
        transitions_prior= transitions(1:432);
        transitions_trans= transitions(433:end);

        transitions_trans=transitions_trans(:);
        transitions_prior=transitions_prior(:);

        transitions_prior = [NaN; transitions_prior(2:end)]; % get the rid of first 0
        transitions_trans = [NaN; transitions_trans(2:end)]; % get rid of the first 0


else % condition 1 who is seeing 6-state line
    disp(participant_num + "condition 1 is running in extracting transitions")
    %% condition 1 & prior learning
     
        third_element_labels = cellfun(@(x) str2double(regexp(x, '(\d+)', 'match', 'once')), temp_stim_MAIN_ONLY);

        third_element_labels_prior = third_element_labels(1:prior_num_trials,1);
        third_element_labels_trans = third_element_labels(prior_num_trials+1:end,1);

        % get unique values: in case the value of position not 1;unique get the first encounter number
        unique_value=unique(third_element_labels_prior, 'stable');

        for iii = 1:length(third_element_labels_prior) 
            if third_element_labels_prior(iii)==unique_value(1)
                third_element_labels_prior(iii)=7;
            elseif third_element_labels_prior(iii)==unique_value(2)
                third_element_labels_prior(iii)=8;
            elseif third_element_labels_prior(iii)==unique_value(3)
                third_element_labels_prior(iii)=9;
            elseif third_element_labels_prior(iii)==unique_value(4)
                third_element_labels_prior(iii)=10;
            elseif third_element_labels_prior(iii)==unique_value(5)
                third_element_labels_prior(iii)=11;
            elseif third_element_labels_prior(iii)==unique_value(6)
                third_element_labels_prior(iii)=12;
            end
        end

        for jjj = 1:length(third_element_labels_prior)-1
            if (third_element_labels_prior(jjj) == 7 && third_element_labels_prior(jjj+1) == 8) || (third_element_labels_prior(jjj) == 8 && third_element_labels_prior(jjj+1) == 7)
                transitions_prior(jjj+1) = 1;
            elseif (third_element_labels_prior(jjj) == 8 && third_element_labels_prior(jjj+1) == 9) || (third_element_labels_prior(jjj) == 9 && third_element_labels_prior(jjj+1) == 8)
                transitions_prior(jjj+1) = 2;
            elseif (third_element_labels_prior(jjj) == 9 && third_element_labels_prior(jjj+1) == 10) || (third_element_labels_prior(jjj) == 10 && third_element_labels_prior(jjj+1) == 9)
                transitions_prior(jjj+1) = 3;
            elseif (third_element_labels_prior(jjj) == 10 && third_element_labels_prior(jjj+1) == 11) || (third_element_labels_prior(jjj) == 11 && third_element_labels_prior(jjj+1) == 10)
                transitions_prior(jjj+1) = 2;
            elseif (third_element_labels_prior(jjj) == 11 && third_element_labels_prior(jjj+1) == 12) || (third_element_labels_prior(jjj) == 12 && third_element_labels_prior(jjj+1) == 11)
                transitions_prior(jjj+1) = 1;
            end
            transitions_prior = transitions_prior(:);

        end


        %% condition 1 & transfer learning
 
        values = [7 8 9 7 10 11 12 10];
        for nnn = 1:8
            third_element_labels_trans(nnn:8:end) = values(nnn);
        end
        for nnn=1:length(third_element_labels_trans)-1
            if third_element_labels_trans(nnn) == 7 && third_element_labels_trans(nnn+1) == 8
                transitions_trans(nnn+1) = 2;
            elseif third_element_labels_trans(nnn) == 8 && third_element_labels_trans(nnn+1) == 9
                transitions_trans(nnn+1) = 1;
            elseif third_element_labels_trans(nnn) == 9 && third_element_labels_trans(nnn+1) == 7
                transitions_trans (nnn+1) = 2;
            elseif third_element_labels_trans(nnn) == 7 && third_element_labels_trans(nnn+1) == 10
                transitions_trans (nnn+1) =3;
            elseif third_element_labels_trans(nnn) == 10 && third_element_labels_trans(nnn+1) == 7
                transitions_trans(nnn+1) =3;
            elseif third_element_labels_trans(nnn) == 10 && third_element_labels_trans(nnn+1) == 11
                transitions_trans(nnn+1) =2;
            elseif third_element_labels_trans(nnn) == 11 && third_element_labels_trans(nnn+1) == 12
                transitions_trans(nnn+1) =1;
            elseif third_element_labels_trans(nnn) == 12 && third_element_labels_trans(nnn+1) == 10
                transitions_trans(nnn+1) =2;
            end
            transitions_trans=transitions_trans(:);
        end
        transitions_prior = [NaN; transitions_prior(2:end)]; % get the rid of first 0
        transitions_trans = [NaN; transitions_trans(2:end)]; % get rid of the first 0


        transitions = vertcat(transitions_prior, transitions_trans);
end
