function run_ppi()
% Recover saved NREM rotations and write per-session PPI distributions.
[cfg,m]=slow_config();
out=getenv('PPI_OUT');
assert(isfile(fullfile(out,'simulation.csv')) && cfg.nshift==10000);
diary(fullfile(out,'run.log'));
finish=onCleanup(@() diary('off'));
for j=1:height(m)
    s=m.session(j);
    dest=fullfile(out,'_work',s+".mat");
    if isfile(dest), continue; end
    start=tic;
    load(fullfile(cfg.cache,s+".mat"),'c');
    ev=group_anchors(c,cfg);
    a=load(fullfile(cfg.control,'events',s,'surrogate_samples.mat'),'plans');
    base=rmfield(a.plans{1},'surrogate');
    clear a
    saved=load(fullfile(cfg.output,'clocks',s+".mat"));
    for g=1:2
        p=slow_plan(c,ev,base,cfg,3*c.fs,g==2,cfg.seed+10*j+g);
        assert(isequal(rmfield(p,'surrogate'),saved.plans{g}));
        ix{g}=[p.actual p.surrogate];
        events(g)=numel(p.actual);
    end
    clear p
    for k=1:5
        band=min(k,4);
        if k==5, band=2; end
        fs=c.fs;
        assert(fs==1000);
        [w,t]=ppi_kernel(mean(cfg.phase_bands(band,:)),fs);
        % Forward projections at every possible start. Guarded windows never
        % include a boundary. Reuse the same series for pre and post samples.
        z=fftfilt(flip(w),double(c.lfp(:)));
        pre=z(1:end);
        off=50+round(t(end)*fs)+200*(k==5);
        post=circshift(z,-off);
        pre=circshift(pre,50);
        assert(off<3000);
        for g=1:2
            [val,un,eff,bal]=ppi_measure(pre,post,ix{g});
            V(g,k,:)=val;
            U(g,k,:)=un;
            E(g,k)=mean(eff(2:end));
            B(g,k)=mean(bal(2:end));
            if j==1 && k==2 && g==1
                % Store an independent direct-projection audit sample.
                test=double(ix{g}(:,[1 2 319 end]));
                signal=double(c.lfp(:));
                save(fullfile(out,'_work','audit.mat'),'signal','test','-v7');
            end
        end
        clear pre post z
    end
    save(dest,'V','U','E','B','events','s','-v7');
    fprintf('PASS %d/29 %s %d/%d events %.1fs\n',j,s,events(1),events(2),toc(start));
end
end
