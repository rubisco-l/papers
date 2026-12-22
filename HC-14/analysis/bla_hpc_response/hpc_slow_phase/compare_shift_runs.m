function compare_shift_runs()
% Compare verified runs by session, not just by total number passing each test.
[cfg,~] = slow_config();
older = fullfile(fileparts(cfg.output),'hpc_slow_phase_20261219_01');
assert(cfg.nshift==10000);
A = csv(older,'coverage');
B = csv(cfg.output,'coverage');
assert(isequal(A(:,1:7),B(:,1:7)));
a = csv(cfg.shift_source,'metrics');
b = csv(cfg.reference,'metrics');
assert(isequal(a(:,1:7),b(:,1:7)));
assert(isequaln(a(a.model=="random",:),b(b.model=="random",:)));
T = table();
for direction=["BLA_to_HPC","HPC_to_BLA"]
    use = a.model=="shift" & a.direction==direction;
    sessions = a.session(use);
    for measure=["erp_max","spectrum_max","spw_spectrum","power","power_spw", ...
            "power_ripple","itpc","itpc_spw","itpc_ripple"]
        T = [T;paired(direction,measure,sessions,a.(measure)(use),b.(measure)(use))];
    end
end
writetable(T,fullfile(cfg.reference,'changed_calls.csv'));
a = csv(older,'session_stats');
b = csv(cfg.output,'session_stats');
assert(isequal(a(:,1:7),b(:,1:7)) && max(abs(a.observed-b.observed))<1e-6);
T = table();
for group=cfg.groups
    for metric=["MRL","power","ITPC"]
        for band=unique(a.band(a.metric==metric))'
            use = a.group==group & a.band==band & a.metric==metric;
            T = [T;paired(group,metric+"_"+band,a.session(use),a.q(use)<cfg.alpha,b.q(use)<cfg.alpha)];
        end
    end
end
writetable(T,fullfile(cfg.output,'changed_calls.csv'));
a = csv(older,'group_stats');
b = csv(cfg.output,'group_stats');
assert(isequal(a(:,1:6),b(:,1:6)));
G = a(:,1:6);
for key=["preferred_deg","delta","p","q"]
    G.(key+"_999") = a.(key);
    G.(key+"_10000") = b.(key);
end
G.changed = (a.q<cfg.alpha)~=(b.q<cfg.alpha);
writetable(G,fullfile(cfg.output,'comparison.csv'));
fprintf('PASS matched observations and sample sizes, %d changed primary decisions.\n', ...
    nnz(G.changed & G.scope=="equal_rat"));
end

function t=csv(path,stem)
% Import literal band labels (exclude date conversion) and numerical fields.
file=fullfile(path,stem+".csv");
opts=detectImportOptions(file,'Delimiter',',','TextType','string');
if ismember('band',opts.VariableNames), opts=setvartype(opts,'band','string'); end
opts.DataLines=[2 Inf];
t=readtable(file,opts);
end

function t=paired(scope,measure,sessions,a,b)
% Record retained, lost and gained calls at the established thresholds.
n=numel(sessions);
old=sum(a); current=sum(b); both=nnz(a & b);
lost=strjoin(sessions(a & ~b),';');
gained=strjoin(sessions(b & ~a),';');
t=table(scope,measure,n,old,current,both,lost,gained);
end
