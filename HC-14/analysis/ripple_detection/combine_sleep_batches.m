function combine_sleep_batches(root, statusFile, batches, output)
% Merge stage summaries only if the scoring files match the QC inventory.
status = readtable(statusFile,'TextType','string');
stages = ["sleep","nrem","rem"];
for stage = stages
    combined = table();
    for batch = batches
        folder = fullfile(root,batch);
        provenance = readtable(fullfile(folder,'detection_provenance_sha256.csv'),'TextType','string');
        rows = readtable(fullfile(folder,'summary',"epoch_"+stage+"_summary.csv"),'TextType','string');
        rows.source_batch = repmat(batch,height(rows),1);
        [found,idx] = ismember(rows.session,status.session);
        assert(all(found));
        for k = 1:height(rows)
            match = endsWith(provenance.path,"/"+rows.session(k)+"/states_1s.csv");
            assert(any(provenance.sha256(match)==status.source_state_sha256(idx(k))));
        end
        rows.qc_pass = status.qc_pass(idx);
        rows.bla_missing = isnan(rows.bla_events);
        combined = [combined; rows]; %#ok<AGROW>
    end
    combined = sortrows(combined,'session');
    assert(isequal(combined.session,sort(status.session)));
    for region = ["hpc","bla"]
        count = combined.(region+"_events");
        rate = combined.(region+"_events_per_hour");
        valid = combined.duration_hours>0 & isfinite(count);
        assert(all(abs(rate(valid).*combined.duration_hours(valid)-count(valid))<1e-6));
    end
    summaries.(stage) = combined;
end
for field = ["hpc_events","bla_events","duration_hours"]
    delta = summaries.sleep.(field)-summaries.nrem.(field)-summaries.rem.(field);
    missing = false(height(status),1);
    if field=="bla_events"
        missing = summaries.sleep.bla_missing;
    end
    assert(all(abs(delta(~missing))<1e-8));
end
assert(~isfolder(output));
mkdir(output);
for stage = stages
    writetable(summaries.(stage),fullfile(output,"epoch_"+stage+"_summary.csv"));
end
end
