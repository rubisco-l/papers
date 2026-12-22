function slow_stats(limit)
% Summarize paired circular shifts. Optional limit supports an early pipeline test.
[cfg,m] = slow_config();
out = cfg.output;
preview = nargin && isequal(limit,"preview");
if preview
    % Interim output verifies real observations against the archived batch.
    % Final output still requires all shifted maps from the current batch.
    cfg.results = fullfile(cfg.cache,'pending');
    out = fullfile(cfg.cache,'preview');
    if ~isfolder(out), mkdir(out); end
elseif nargin
    m = m(1:limit,:);
    out = fullfile(cfg.cache,'test');
    if ~isfolder(out), mkdir(out); end
end
R = cfg.nshift+1;
N = height(m);
for j=1:N
    x = load(fullfile(cfg.results,m.session(j)+".mat"),'D');
    d = x.D;
    assert(d.session==m.session(j));
    assert(size(d.vec,3)==R && size(d.tf,3)==R);
    A(j,:,:,:) = d.vec;
    B(j,:,:,:) = d.tf;
    H(j,:,:,:) = d.hist;
    Null(j,:,:,:) = d.null_hist;
    E(j,:,:,:) = d.exposure;
    n(j,:) = [d.events d.isolated];
    nPhase(j,:) = cellfun(@numel,d.ids);
    if preview
        ref=fullfile(fileparts(cfg.output),'hpc_slow_phase_20261219_01','sessions');
        prior=load(fullfile(ref,m.session(j)+".mat"),'D');
        assert(isequal(prior.D.event_id,d.event_id) && isequal(prior.D.hist,d.hist));
        errors(j)=max(abs(prior.D.tf(:,:,1)-d.tf(:,:,1)),[],'all');
    else
        errors(j) = max(d.err,[],'all');
    end
end
assert(all(sum(H,4)==repmat(nPhase,1,1,4),'all') && max(errors)<1e-6);
qc = table(m.session,m.rat,m.sleep_qc_flag,n(:,1),n(:,2),nPhase(:,1),nPhase(:,2),errors', ...
    'VariableNames',{'session','rat','flagged','all_tf','isolated_tf','all_phase','isolated_phase','max_cox_error'});
writetable(qc,fullfile(out,'coverage.csv'));
T = table(); G = table(); U = table();
names = ["MRL","common_phase","power","ITPC"];
rats = unique(m.rat);
for g=1:2
    group = cfg.groups(g);
    for k=1:4
        band = cfg.labels(k);
        v = reshape(A(:,g,k,:),N,R);
        count = nPhase(:,g);
        ppc = (count.*abs(v).^2-1)./(count-1);
        t = row_table(m,group,band,"MRL",count,abs(v));
        t.preferred_deg = mod(rad2deg(angle(v(:,1))),360);
        t.ppc = ppc(:,1);
        t.null_ppc = mean(ppc(:,2:end),2);
        t.rayleigh_z = count.*abs(v(:,1)).^2;
        T = [T;t];
        h = reshape(H(:,g,k,:),N,[]);
        e = reshape(E(:,g,k,:),N,[]);
        shifted = reshape(Null(:,g,k,:),N,[]);
        for j=1:N
            nb = size(h,2);
            u = table(repmat(m.session(j),nb,1),repmat(m.rat(j),nb,1), ...
                repmat(group,nb,1),repmat(band,nb,1), ...
                (cfg.edges(1:end-1)+diff(cfg.edges)/2)',h(j,:)', ...
                shifted(j,:)',e(j,:)',h(j,:)'./count(j)./e(j,:)', ...
                shifted(j,:)'./count(j)./e(j,:)', ...
                'VariableNames',{'session','rat','group','band','degrees','events', ...
                'shift_events','exposure','relative_rate','shift_rate'});
            U = [U;u];
        end
        % Strength permits different preferred angles. The vector test asks
        % whether mean phase vectors align after removing the shift baseline.
        G = [G;group_table(m,rats,group,band,names(1),abs(v),count)];
        G = [G;group_table(m,rats,group,band,names(2),v-mean(v,2),count)];
    end
    for k=1:2
        z = reshape(B(:,g,k,:),N,R);
        T = [T;row_table(m,group,"2-8",names(k+2),n(:,g),z)];
        G = [G;group_table(m,rats,group,"2-8",names(k+2),z,n(:,g))];
    end
end
% One family for phase and another for the two ROI outcomes at each level.
for phase=[true false]
    rows = (T.metric=="MRL")==phase;
    T.q(rows) = bh(T.p(rows));
    for scope=unique(G.scope)'
        rows = G.scope==scope & (ismember(G.metric,names(1:2))==phase);
        G.q(rows) = bh(G.p(rows));
    end
end
writetable(T,fullfile(out,'session_stats.csv'));
writetable(G,fullfile(out,'group_stats.csv'));
writetable(U,fullfile(out,'phase_bins.csv'));
animal_summary(G,T,U,out,cfg);
if ~preview, contact_check(cfg,m,out); end
disp(G(G.scope=="equal_rat",{'group','band','metric','delta','preferred_deg','p','q'}));
fprintf('PASS %d sessions, %d animals, %d phase events, %d isolated\n', ...
    N,numel(rats),sum(nPhase(:,1)),sum(nPhase(:,2)));
if nargin, return; end
files = [dir(fullfile(cfg.here,'*.m'));dir(fullfile(cfg.here,'*.py'))];
code = fullfile({files.folder}',{files.name}');
paths = {cfg.manifest;fullfile(cfg.output,'input_sha256.csv')};
for s=m.session'
    paths = [paths;{char(fullfile(cfg.control,'events',s,'surrogate_samples.mat'))}; ...
        cellstr(fullfile(cfg.control,cfg.methods(3:4)',s+"_BLA_to_HPC.mat")); ...
        {char(fullfile(cfg.results,s+".mat"))}];
end
analysis_provenance(cfg.output,cfg,paths,code, ...
    'Circular shifts only. Group weights are equal across rats then sessions.','stats');
end

function t = row_table(m,group,band,metric,count,Y)
% Each session has one observation and matched within-epoch shifts.
n = height(m);
observed = Y(:,1); baseline = mean(Y(:,2:end),2);
delta = observed-baseline;
p = (1+sum(Y(:,2:end)>=observed,2))/size(Y,2);
empty = nan(n,1);
t = table(m.session,m.rat,m.sleep_qc_flag,repmat(group,n,1),repmat(band,n,1), ...
    repmat(metric,n,1),count,observed,baseline,delta,p,empty,empty,empty,empty,empty, ...
    'VariableNames',{'session','rat','flagged','group','band','metric','events', ...
    'observed','baseline','delta','p','q','preferred_deg','ppc','null_ppc','rayleigh_z'});
end

function G = group_table(m,rats,group,band,metric,X,count)
% Test equal-animal statistics against independently shifted sessions.
G = table();
for scope=["equal_rat","qc_pass",rats']
    use = true(height(m),1);
    if scope=="qc_pass", use = ~logical(m.sleep_qc_flag); end
    if startsWith(scope,"Rat"), use = m.rat==scope; end
    if ~any(use), continue; end
    animals = unique(m.rat(use));
    V = zeros(numel(animals),size(X,2));
    for j=1:numel(animals)
        V(j,:) = mean(X(use & m.rat==animals(j),:),1);
    end
    y = mean(V,1);
    preferred_deg = NaN;
    if metric=="common_phase"
        preferred_deg = mod(rad2deg(angle(y(1))),360);
        y = abs(y);
    end
    observed = y(1);
    baseline = mean(y(2:end));
    delta = observed-baseline;
    p = (1+nnz(y(2:end)>=observed))/numel(y);
    q = NaN;
    low = prctile(y(2:end),2.5);
    high = prctile(y(2:end),97.5);
    sessions = nnz(use);
    events = sum(count(use));
    G = [G;table(scope,group,band,metric,sessions,events,observed,baseline,delta, ...
        low,high,p,q,preferred_deg)];
end
end

function q = bh(p)
% Benjamini-Hochberg adjusted one-sided Monte Carlo probabilities.
[v,ix] = sort(p(:));
n = numel(p);
q = zeros(n,1);
q(ix) = min(1,flipud(cummin(flipud(v.*n./(1:n)'))));
end
