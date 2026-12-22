function sim_ppi()
% Seeded synthetic two-sided LFP windows on a circular grid of candidate trials.
% Save matched tests for selection, full reset and an additive evoked deflection.
rng(41221);
fs=1000; f=2.75;
[w,t]=ppi_kernel(f,fs);
n=12000;
phi=2*pi*rand(1,n);
% Select times with a phase preference while retaining support around the circle.
ev=find(rand(1,n)<.05*(1+.6*cos(phi-2.58)));
ix=uint32(1+mod(ev(:)-1+[0 randperm(n-1,10000)],n));
t=t+.05;
pre=w.'*(cos(2*pi*f*(t-t(end)-.05)+phi)+randn(numel(t),n));
noise=randn(numel(t),n);
after=phi+.8*randn(1,n);
rows=table();
for name=["selection","reset","additive_ERP","weak_memory_reset"]
    p=after;
    if name=="reset", p(ev)=pi+.35*randn(size(ev)); end
    % Stress test detection when baseline phase preservation is already weak.
    if name=="weak_memory_reset"
        p=phi+3*randn(1,n);
        p(ev)=pi+.35*randn(size(ev));
    end
    for shift=[0 .2]
        tt=t+shift;
        y=cos(2*pi*f*tt+p)+noise;
        if name=="additive_ERP"
            y(:,ev)=y(:,ev)+3*exp(-.5*((tt-.28)/.065).^2);
        end
        post=w.'*y;
        [v,raw,ess,imb]=ppi_measure(pre(:),post(:),ix);
        null=v(2:end);
        rows=[rows;table(name,round(1000*tt(1)),v(1),mean(null),mean(raw(2:end)), ...
            (1+sum(null<=v(1)))/10001,mean(ess),mean(imb), ...
            'VariableNames',{'scenario','start_ms','PPI','matched','raw','p_lower','ess','imbalance'})];
    end
end
disp(rows);
writetable(rows,fullfile(getenv('PPI_OUT'),'simulation.csv'));
end
