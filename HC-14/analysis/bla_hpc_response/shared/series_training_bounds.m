function limits = series_training_bounds(s)
% Get the main run on the recording clock, flanked by the detector's sleep epochs.
fid = fopen(s.cat,'r');
assert(fid>=0,'Missing cat.evt');
closer = onCleanup(@()fclose(fid));
v = textscan(fid,'%f %[^\n]');
time = v{1}/1000;
label = lower(strtrim(string(v{2})));
assert(mod(numel(time),2)==0,'Invalid cat timeline');
left = time(1:2:end);
right = time(2:2:end);
names = label(1:2:end);
run = find(endsWith(names,'-run') & ...
    left>=min(s.epochs(:,2))-1e-7 & right<=max(s.epochs(:,1))+1e-7);
assert(isscalar(run),'Ambiguous main run: %s',s.name);
limits = [left(run) right(run)];
end
