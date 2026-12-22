function phase_figure_data()
% Reconstruct all-event delta rate nulls and one illustrative matched-contact trace.
% Use the verified slow-phase and Cox caches; write tables to PHASE_FIG.
[cfg,m]=slow_config();
out=getenv('PHASE_FIG');
assert(cfg.nshift==10000 && height(m)==29);
for j=1:height(m)
    load(fullfile(cfg.results,m.session(j)+".mat"),'D');
    v(j,:)=reshape(D.vec(1,2,:),1,[]);
end
w=zeros(height(m),1);
for rat=unique(m.rat)'
    mask=m.rat==rat;
    w(mask)=1/(3*sum(mask));
end
theta=mod(rad2deg(angle(w'*(v(:,1)-mean(v,2)))),360);
assert(abs(theta-148.354314545749)<1e-7);
[~,ord]=sort(abs(v(:,1)));
example=ord(15);
dots=table(m.session,m.rat,mod(rad2deg(angle(v(:,1))),360),abs(v(:,1)), ...
    'VariableNames',{'session','rat','phase','mrl'});
writetable(dots,fullfile(out,'directions.csv'));
rate=zeros(18,10001);
for j=[example setdiff(1:29,example)]
    s=m.session(j);
    load(fullfile(cfg.cache,s+".mat"),'c');
    load(fullfile(cfg.results,s+".mat"),'D');
    a=load(fullfile(cfg.control,'events',s,'surrogate_samples.mat'),'plans');
    base=rmfield(a.plans{1},'surrogate');
    clear a
    ev=group_anchors(c,cfg);
    p=slow_plan(c,ev,base,cfg,3*c.fs,false,cfg.seed+10*j+1);
    assert(isequal(p.shifts,D.offsets{1}) && isequal(p.ids,D.ids{1}));
    [phase,delta]=angles_delta(c,cfg);
    assert(max(abs(phase(p.actual)-D.degrees(:,2)))<1e-7);
    if j==example
        % Illustrate the group direction, preferring typical detector strength.
        power=ev.peak_normed_power(p.ids);
        near=find(abs(phase(p.actual)-theta)<10);
        [~,r]=min(abs(power(near)-median(power)));
        id=near(r);
        dual=load(fullfile(cfg.control,'_work',s+".mat"),'c');
        assert(isequal(dual.c.lfp(:,2),c.lfp(:)));
        t=(-600:600)';
        center=double(p.actual(id));
        raw=double(dual.c.lfp(center+(-2000:2000),1));
        [b,h]=butter(3,[100 300]/500,'bandpass');
        ripple=filtfilt(b,h,raw);
        trace=table(t,raw(2001+t),ripple(2001+t),double(c.lfp(center+t)),delta(center+t), ...
            'VariableNames',{'ms','bla','ripple','hpc','delta'});
        writetable(trace,fullfile(out,'trace.csv'));
        meta=table(s,D.event_id(id),D.peak_s(id),phase(center),theta, ...
            'VariableNames',{'session','event_id','peak_s','phase','direction'});
        writetable(meta,fullfile(out,'example.csv'));
        disp(meta)
    end
    hist=zeros(18,10001);
    ix=[p.actual p.surrogate];
    for first=1:250:10001
        cols=first:min(first+249,10001);
        z=1+floor(phase(ix(:,cols))/20)+18*(0:numel(cols)-1);
        hist(:,cols)=reshape(accumarray(z(:),1,[18*numel(cols) 1]),18,[]);
    end
    assert(max(abs(mean(hist(:,2:end),2)-reshape(D.null_hist(1,2,:),[],1)))<1e-6);
    rate=rate+w(j)*hist/numel(p.actual)./reshape(D.exposure(1,2,:),[],1);
    fprintf('PASS %s\n',s);
end
null=rate(:,2:end);
profile=table((10:20:350)',rate(:,1),mean(null,2),quantile(null,.025,2),quantile(null,.975,2), ...
    'VariableNames',{'phase','observed','reference','low','high'});
writetable(profile,fullfile(out,'rates.csv'));
save(fullfile(out,'_work','rates.mat'),'rate','-v7');
end

function [phi,delta]=angles_delta(c,cfg)
% Same reflected per-segment Hilbert estimator as slow_session, retaining voltage.
[z,p,k]=butter(cfg.order,[1.5 4]/(c.fs/2),'bandpass');
[sos,g]=zp2sos(z,p,k);
pad=cfg.reflect_s*c.fs;
phi=nan(sum(c.count),1);
delta=phi;
for j=find(c.count>2*cfg.guard_s*c.fs)'
    n=c.count(j);
    pos=c.pos(j);
    rel=mod((-pad:n+pad-1)',2*(n-1));
    y=hilbert(filtfilt(sos,g,double(c.lfp(pos+min(rel,2*(n-1)-rel)))));
    at=0:n-1;
    phi(pos+at)=mod(rad2deg(angle(y(pad+1+at))),360);
    delta(pos+at)=real(y(pad+1+at));
end
end
