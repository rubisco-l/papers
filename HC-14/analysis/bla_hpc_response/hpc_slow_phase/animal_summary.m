function animal_summary(G,T,U,out,cfg)
% Summarize exposure-adjusted curves and assess animal-level sign consistency.
% Each delta uses the same circular-shift baseline as the primary tests.
P = table();
A = table();
primary = G(G.scope=="equal_rat" & G.metric~="common_phase",:);
for j=1:height(primary)
    row = primary(j,:);
    group = row.group;
    metric = row.metric;
    band = row.band;
    sel = G.group==group & G.band==band & G.metric==metric & startsWith(G.scope,"Rat");
    delta = G.delta(sel);
    n_pos = nnz(delta>0);
    n_rats = nnz(delta~=0);
    % Exact upper binomial tail under equally likely signs, omitting zeros.
    p_sign = sum(arrayfun(@(k) nchoosek(n_rats,k),n_pos:n_rats))/2^n_rats;
    use = T.group==group & T.band==band & T.metric==metric;
    n_sessions = nnz(use);
    positive = nnz(T.delta(use)>0);
    fdr_hits = nnz(T.q(use)<cfg.alpha);
    A = [A;table(group,band,metric,n_sessions,positive,fdr_hits,n_rats,n_pos,p_sign)];
    if metric~="MRL", continue; end
    z = U(U.group==group & U.band==band,:);
    for scope=["equal_rat";unique(z.rat)]'
        ids = unique(z.rat);
        if scope~="equal_rat", ids = scope; end
        n = numel(cfg.edges)-1;
        rate = zeros(n,1); baseline = rate;
        for r=ids'
            sub = z(z.rat==r,:);
            rate = rate+mean(reshape(sub.relative_rate,n,[]),2)/numel(ids);
            baseline = baseline+mean(reshape(sub.shift_rate,n,[]),2)/numel(ids);
        end
        item = table(repmat(scope,n,1),repmat(group,n,1),repmat(band,n,1), ...
            z.degrees(1:n),rate,baseline,'VariableNames', ...
            {'scope','group','band','degrees','relative_rate','shift_rate'});
        P = [P;item];
    end
end
writetable(P,fullfile(out,'phase_profiles.csv'));
writetable(A,fullfile(out,'animal_consistency.csv'));
end
