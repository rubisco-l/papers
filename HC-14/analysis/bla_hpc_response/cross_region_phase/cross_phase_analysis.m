function [rows,detail,files] = cross_phase_analysis(s,cfg)
% Test phase locking across events using one same-shank BLA bipolar pair.
p = s.pairs(s.pairs.group==1,:);
data = table('Size',[0 10],'VariableTypes',repmat({'double'},1,10), ...
    'VariableNames',{'event_id','cycles','rms_ratio','actual_spikes','pseudo_spikes', ...
    'actual_phase_real','actual_phase_imag','pseudo_phase_real','pseudo_phase_imag','reference_channel0'});
v = nan(1,4);
n = 0;
reason = "no_eligible_same_shank_reference";
if isfinite(s.blaRef) && ~isempty(p)
    nP = height(p);
    radius = round(.20*s.fs);
    at = [p.bla_s;p.pseudo_s];
    raw = read_series_lfp(s,s.blaChannel,at,radius)-read_series_lfp(s,s.blaRef,at,radius);
    [b,a] = butter(3,[100 300]/(s.fs/2),'bandpass');
    z = hilbert(filtfilt(b,a,raw));
    onset = s.bla.start_s(p.bla_event_row)-p.bla_s;
    stop = s.bla.stop_s(p.bla_event_row)-p.bla_s;
    bounds = round([onset stop]*s.fs)+radius+1;
    cycles = zeros(nP,1);
    ratio = cycles;
    for j = 1:nP
        support = bounds(j,1):bounds(j,2);
        phi = unwrap(angle(z(support,j)));
        cycles(j) = (phi(end)-phi(1))/(2*pi);
        ratio(j) = rms(abs(z(support,j)))/max(eps,rms(abs(z(support,nP+j))));
    end
    clean = cycles>=3 & ratio>=1.5;
    n = nnz(clean);
    select = find(clean);
    allAnchors = [p.bla_s(select);p.pseudo_s(select)];
    ix = [select;nP+select];
    relative = [onset(select) stop(select);onset(select) stop(select)];
    k = count_through(s.pooled,allAnchors+relative);
    spikes = diff(k,1,2);
    summed = complex(zeros(2*n,1));
    for j = 1:2*n
        pts = s.pooled(k(j,1)+1:k(j,2));
        sample = round((pts-allAnchors(j))*s.fs)+radius+1;
        summed(j) = sum(exp(1i*angle(z(sample,ix(j)))));
    end
    aZ = summed(1:n); pZ = summed(n+1:end);
    aN = spikes(1:n); pN = spikes(n+1:end);
    data = table(p.bla_event_row(select),cycles(select),ratio(select),aN,pN, ...
        real(aZ),imag(aZ),real(pZ),imag(pZ),repmat(s.blaRef,n,1), ...
        'VariableNames',data.Properties.VariableNames);
    reason = "insufficient_bipolar_events_or_spikes";
    if n>=cfg.minimum_phase_pairs && min(sum(aN),sum(pN))>=cfg.minimum_phase_spikes && ...
            min(nnz(aN),nnz(pN))>=2
        v(1) = ppc(aZ,aN);
        v(2) = ppc(pZ,pN);
        v(3) = v(1)-v(2);
        z1 = exp(2i*pi*rand(n,cfg.phase_shuffles)).*aZ;
        z2 = exp(2i*pi*rand(n,cfg.phase_shuffles)).*pZ;
        null = ppc(z1,aN)-ppc(z2,pN);
        v(4) = (1+sum(abs(null)>=abs(v(3))))/(cfg.phase_shuffles+1);
        reason = "";
    end
end
rows = [series_metric("between_event_ppc",v(3),n,"PPC difference",reason); ...
    series_metric("actual_ppc",v(1),n,"PPC",reason); ...
    series_metric("pseudo_ppc",v(2),n,"PPC",reason); ...
    series_metric("session_rotation_p",v(4),n,"p-value",reason)];
detail = struct('phase_events',data);
files = {};
end

function v = ppc(z,n)
% Use cross-event spike pairs so that within-event bursts do not inflate PPC.
v = (abs(sum(z,1)).^2-sum(abs(z).^2,1)) / (sum(n)^2-sum(n.^2));
end
