function track_run
addpath('analysis/behavior_fig1')
cfg=config(); out="result/bla_hpc_response/unit_danger/02_zones";
T=readtable('result/bla_hpc_response/peth_prepost_29sessions/task.csv','TextType','string');
Q=table();
for i=1:height(T)
 s=T.session(i); stem=fullfile(cfg.dataRoot,T.rat(i),s,s);
 start=T.run_start_s(i); stop=T.run_stop_s(i);
 xml=fileread(stem+".xml"); fs=str2double(regexp(xml,'<video>\s*<samplingRate>([^<]+)','tokens','once'));
 [ts,labels]=readEvents(stem+".cat.evt");
 files=find(ts>=start-1e-6 & ts<stop-1e-6 & startsWith(labels,"beginning"));
 t=[]; x=[]; signed=[]; observed=[];
 for k=files'
  f=fullfile(fileparts(stem),extractAfter(labels(k),"beginning of ")+".whl");
  raw=readWhl(f); frames=size(raw,1);
  assert(abs(frames/fs-(ts(k+1)-ts(k)))<2/fs,char(s))
  xx=raw(:,1:2:end); xx(xx<0|raw(:,2:2:end)<0)=NaN;
  y=mean(xx,2,'omitnan')*cfg.cmPerPixel; observed=[observed;y];
  gaps=logicalIntervals(~isfinite(y));
  for j=1:size(gaps,1)
   a=gaps(j,1)-1; b=gaps(j,2)+1;
   if a>0 && b<=frames && (b-a-1)/fs<=cfg.maxInterpS
    y(a:b)=interp1([a b],y([a b]),a:b);
   end
  end
  v=nan(size(y)); blocks=logicalIntervals(isfinite(y));
  for j=1:size(blocks,1)
   ix=blocks(j,1):blocks(j,2);
   if numel(ix)>1
    y(ix)=movmedian(y(ix),cfg.positionMedianFrames);
    v(ix)=gaussianVelocity(y(ix),fs,cfg.speedSigmaFrames);
   end
  end
  t=[t;ts(k)+(0:frames-1)'/fs]; signed=[signed;v]; x=[x;y];
 end
 ap=readEvents(stem+".puf.evt"); puff=ap(ap>=start & ap<stop);
 run=struct('puffs',puff,'start',start,'t',t,'x',x,'observed',observed,'combined_offset_frames',NaN,'signed',signed,'v',abs(signed));
 limits=quantile(x,[.01 .99]); d=struct('session',s,'epoch',[run run],'fs',fs,'allPuffs',ap,'limits',limits,'authorPuff',[]);
 path=fullfile(fileparts(stem),"airpuff.mat");
 if isfile(path)
  a=load(path,'airpuff');
  if isfield(a,'airpuff'),d.authorPuff=[a.airpuff.loc*cfg.cmPerPixel,2*strcmp(a.airpuff.dir,'LtoR')-1];end
 end
 [zone,events]=infer_puff(d,cfg);
 Q=[Q;table(s,numel(puff),zone.groups,zone.direction,zone.x,zone.agreement,zone.mad,zone.valid,zone.source,mean(isfinite(x)),...
 'VariableNames',{'session','puffs','groups','direction','center','agreement','mad','valid','source','tracked'})];
 save(fullfile(out,s+".mat"),'zone','events','t','x','signed','fs','puff','limits','-v7')
 writetable(Q,fullfile(out,'tracking.csv'))
end
end
function [time, label] = readEvents(file)
fid = fopen(file,'r');
assert(fid >= 0, 'Cannot read %s.', file);
cleanup = onCleanup(@() fclose(fid));
a = textscan(fid,'%f%[^\n]','Delimiter','','Whitespace',' \t\r','EndOfLine','\n');
time = a{1}/1000;
label = strtrim(string(a{2}));
assert(all(isfinite(time)) && all(diff(time) >= 0), 'Invalid event times in %s.', file);
end

function data = readWhl(file)
fid = fopen(file,'r');
assert(fid >= 0, 'Cannot read %s.', file);
head = fgetl(fid);
fclose(fid);
delimiter = char(9);
if contains(head,','), delimiter = ','; end
if ~contains(head,delimiter), delimiter = ' '; end
data = readmatrix(file,'FileType','text','Delimiter',delimiter);
assert(size(data,2) == 4 || size(data,2) == 2, 'Invalid WHL LED columns in %s.', file);
end

function v = gaussianVelocity(x,fs,sigma)
% Same Gaussian-then-difference convention as FMAToolbox LinearVelocity.
h = -ceil(4*sigma):ceil(4*sigma);
w = exp(-h.^2/(2*sigma^2));
w = w/sum(w);
smoothed = conv(x,w,'same')./conv(ones(size(x)),w,'same');
v = gradient(smoothed)*fs;
end
