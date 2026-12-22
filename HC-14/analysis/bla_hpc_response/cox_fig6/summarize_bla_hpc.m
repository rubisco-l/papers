function summarize_bla_hpc(cfg,rows)
% Pair MATLAB estimates by session and report the intersection of both controls.
% Input rows come from summarize_cox_all. dPAC uses a separate block null.
a = sortrows(rows(rows.direction=="BLA_to_HPC" & rows.model=="random",:),'session');
b = sortrows(rows(rows.direction=="BLA_to_HPC" & rows.model=="shift",:),'session');
assert(height(a)==cfg.expected_sessions && isequal(a.session,b.session));
assert(isequal(a.events,b.events) && isequal(a.flagged,b.flagged));
q = cox_sleep_qc(a,cfg);
assert(isequal(logical(a.flagged),q.sleep_qc_flag));
pac = readtable(fullfile(cfg.output,cfg.methods(5),'by_session.csv'),'TextType','string');
pac = sortrows(pac(pac.direction=="BLA_to_HPC",:),'session');
assert(isequal(a.session,pac.session));
v = a(:,{'session','rat','flagged','events','clean_min','blocks'});
for k = ["erp_max_p","spectrum_max_p","spw_spectrum_z","power_spw_delta","itpc_spw_delta"]
    v.(k+"_random") = a.(k);
    v.(k+"_shift") = b.(k);
end
v.pac_phase_hz = pac.phase_hz;
v.pac_amplitude_hz = pac.response_hz;
v.pac_min_cluster_p = pac.cluster_p;
a.pac_peak_roi = pac.phase_hz>=2 & pac.phase_hz<=8 & ...
    pac.response_hz>=100 & pac.response_hz<=200;
t = table();
for measure = ["erp_max","spectrum_max","spw_spectrum","power","power_spw", ...
        "power_ripple","itpc","itpc_spw","itpc_ripple","pac","pac_roi","pac_peak_roi"]
    singleTest = startsWith(measure,"pac");
    if singleTest
        v.(measure) = a.(measure);
    else
        v.(measure+"_both") = a.(measure) & b.(measure);
    end
    for group = ["all","qc_pass",unique(a.rat)']
        use = true(height(a),1);
        if group=="qc_pass", use = ~a.flagged; end
        if startsWith(group,"Rat"), use = a.rat==group; end
        total = nnz(use);
        first = nnz(a.(measure)(use));
        second = NaN;
        both = NaN;
        if ~singleTest
            second = nnz(b.(measure)(use));
            both = nnz(v.(measure+"_both")(use));
        end
        t = [t; table(group,measure,total,first,second,both)];
    end
end
writetable(v,fullfile(cfg.output,'bla_hpc_sessions.csv'));
writetable(t,fullfile(cfg.output,'bla_hpc_counts.csv'));
end
