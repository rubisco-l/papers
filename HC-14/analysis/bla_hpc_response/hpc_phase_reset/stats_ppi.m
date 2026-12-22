function stats_ppi()
% Aggregate observed and rotated PPI with equal animal weights; write tidy tables.
[cfg,m]=slow_config();
out=getenv('PPI_OUT');
cov=readtable(fullfile(cfg.output,'coverage.csv'),'TextType','string');
assert(isequal(cov.session,m.session));
for j=1:height(m)
    a=load(fullfile(out,'_work',m.session(j)+".mat"));
    assert(a.s==m.session(j) && isequal(a.events,[cov.all_phase(j),cov.isolated_phase(j)]));
    X(:,:,:,j)=a.V; Y(:,:,:,j)=a.U;
    E(:,:,j)=a.E; B(:,:,j)=a.B;
end
assert(all(isfinite(X),'all') && max(X,[],'all')<=1);
rats=unique(m.rat);
names=[m.session;rats;"equal_rat";"qc_pass"];
bands=[cfg.labels "1.5-4_late"];
T=table();
for j=1:numel(names)
    name=names(j);
    use=true(height(m),1);
    if j<=height(m), use=m.session==name;
    elseif any(rats==name), use=m.rat==name;
    elseif name=="qc_pass", use=cov.flagged==0;
    end
    w=zeros(height(m),1);
    for rat=unique(m.rat(use))'
        pick=use & m.rat==rat;
        w(pick)=1/nnz(pick);
    end
    w=w/sum(w);
    for g=1:2
        for k=1:5
            v=squeeze(X(g,k,:,:))*w;
            u=squeeze(Y(g,k,:,:))*w;
            null=v(2:end);
            p=(1+sum(null<=v(1)))/numel(v);
            T=[T;table(name,cfg.groups(g),bands(k),nnz(use),v(1),mean(null), ...
                v(1)-mean(null),quantile(null,.025),quantile(null,.975),p, ...
                mean(u(2:end)),squeeze(E(g,k,:))'*w,squeeze(B(g,k,:))'*w, ...
                'VariableNames',{'scope','group','band','sessions','observed','matched', ...
                'delta','lo','hi','p','unmatched','ess','imbalance'})];
        end
    end
end
% Adjust all ten planned comparisons jointly per summary, 290 jointly per session family.
T.q=nan(height(T),1);
for id=["sessions";names(30:end)]'
    if id=="sessions", pick=ismember(T.scope,m.session);
    else, pick=T.scope==id; end
    [p,ord]=sort(T.p(pick));
    q=flip(cummin(flip(p.*numel(p)./(1:numel(p))')));
    rows=find(pick);
    T.q(rows(ord))=q;
end
writetable(T,fullfile(out,'stats.csv'));
disp(T(T.scope=="equal_rat",:));
end
