function x = read_series_lfp(s, channel, centers, radius)
% Return interleaved LFP snippets (samples by anchors), using merged on-disk reads.
n = numel(centers);
x = zeros(2*radius+1,n);
if n == 0, return; end
[at,order] = sort(round(centers(:)*s.fs));
assert(all(at-radius>=0 & at+radius<s.lfpSamples),'Invalid LFP sample window');
cuts = [0; find(diff(at)>2*radius+round(.10*s.fs)); n];
fid = fopen(s.lfp,'r','ieee-le');
assert(fid>=0,'Unable to open %s',s.lfp);
closeFile = onCleanup(@()fclose(fid));
for j = 1:numel(cuts)-1
    use = cuts(j)+1:cuts(j+1);
    first = at(use(1))-radius;
    len = at(use(end))+radius-first+1;
    assert(fseek(fid,2*(first*s.nch+channel),'bof')==0,'LFP seek failed');
    wave = fread(fid,len,'1*int16=>double',2*(s.nch-1));
    assert(numel(wave)==len,'Short LFP read');
    x(:,order(use)) = wave(at(use)'-first+1+(-radius:radius)');
end
end
