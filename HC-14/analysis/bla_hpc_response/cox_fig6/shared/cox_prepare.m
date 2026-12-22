function c = cox_prepare(s,cfg)
% Read the selected contacts and align ripple-envelope peaks on the 1 kHz clock.
[p,q] = rat(cfg.analysis_fs/s.fs);
assert(mod(cfg.analysis_fs,cfg.tf_fs)==0);
[bh,ah] = butter(2,cfg.highpass_hz/(s.fs/2),'high');
filterBank = cell(2,2);
for r = 1:2
    [filterBank{r,:}] = butter(3,s.params(r).passband_hz/(s.fs/2),'bandpass');
end
first = ceil(s.clean(:,1)*s.fs/q)*q;
stop = ceil(s.clean(:,2)*s.fs);
% Drop sub-filter-length fragments only and retain their exact cleaned intervals.
keep = stop-first > 3*(max(length(bh),length(ah))-1);
first = first(keep);
stop = stop(keep);
c.first = (first/q)*p;
c.count = ceil((stop-first)*p/q);
c.pos = [1;1+cumsum(c.count(1:end-1))];
c.lfp = zeros(sum(c.count),2,'single');
c.anchors = cell(1,2);
for r = 1:2
    t = s.events{r};
    c.anchors{r} = addvars(t, nan(height(t),1),zeros(height(t),1), ...
        false(height(t),1),'NewVariableNames',{'envelope_peak_s','trial','accepted'});
end
for k = 1:numel(first)
    raw = read_contacts(s,first(k),stop(k));
    ix = c.pos(k)+(0:c.count(k)-1);
    c.lfp(ix,:) = single(resample(filtfilt(bh,ah,raw),p,q));
    for r = 1:2
        t = c.anchors{r};
        at = find(t.start_s>=first(k)/s.fs-1e-9 & t.stop_s<(stop(k)-1)/s.fs+1e-9);
        if isempty(at), continue; end
        y = abs(hilbert(filtfilt(filterBank{r,1},filterBank{r,2},raw(:,r))));
        a = max(1,round(t.start_s(at)*s.fs)-first(k)+1);
        b = min(length(y),round(t.stop_s(at)*s.fs)-first(k)+1);
        for j = 1:numel(at)
            [~,d] = max(y(a(j):b(j)));
            t.envelope_peak_s(at(j)) = (first(k)+a(j)+d-2)/s.fs;
        end
        t.trial(at) = k;
        c.anchors{r} = t;
    end
end
c.fs = cfg.analysis_fs;
c.duration = sum(c.count)/c.fs;
end

function x = read_contacts(s,first,stop)
% Read both selected interleaved contacts in bounded chunks, using one disk pass.
x = zeros(stop-first,2);
fid = fopen(s.lfp,'r','ieee-le');
assert(fid>=0,'Could not open %s',s.lfp);
closeFile = onCleanup(@() fclose(fid));
assert(fseek(fid,2*s.nch*first,'bof')==0);
channels = [s.params.channel0]+1;
chunk = 200000;
for a = 1:chunk:size(x,1)
    n = min(chunk,size(x,1)-a+1);
    y = fread(fid,[s.nch n],'int16=>int16');
    assert(size(y,2)==n,'Short read on %s',s.lfp);
    x(a:a+n-1,:) = double(y(channels,:)');
end
end
