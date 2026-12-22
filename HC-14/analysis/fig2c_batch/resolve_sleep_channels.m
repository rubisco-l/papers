function out=resolve_sleep_channels(cfg,session)
% Resolve one session's sleep-scoring channels, verifying recorded metadata.
% Inputs: cfg paths and session name. Output: channel IDs and provenance.
rat=session(1:5);stem=fullfile(cfg.dataRoot,rat,session,session);
configFile=fullfile(fileparts(mfilename('fullpath')),'sleep_session_channels.csv');
T=readtable(configFile,'TextType','string','Delimiter',',');r=T(T.session==string(session),:);
assert(height(r)==1,'Session channel configuration missing or duplicated: %s',session);
shanks=str2double(split(r.hippocampal_shanks,';'))';accel=str2double(split(r.accelerometer_channels,';'))';
assert(all(isfinite(shanks))&&all(shanks>=1)&&all(fix(shanks)==shanks));
assert(all(isfinite(accel))&&all(accel>=0)&&all(fix(accel)==accel));
x=xmlread([stem '.xml']);acq=x.getElementsByTagName('acquisitionSystem').item(0);
nch=str2double(char(acq.getElementsByTagName('nChannels').item(0).getTextContent));
groups=x.getElementsByTagName('anatomicalDescription').item(0).getElementsByTagName('group');
assert(all(shanks<=groups.getLength())&&all(accel<nch),'Configured channels outside XML');
files=dir([stem '*presleep.ini']);if isempty(files),files=dir([stem '*sleep.ini']);end
assert(~isempty(files),'No sleep acquisition INI found for %s',session);[~,order]=sort({files.name});files=files(order);ini=fullfile(files(1).folder,files(1).name);txt=fileread(ini);
nm=regexp(txt,'(?m)^TabNames=([^\r\n]+)','tokens','once');assert(~isempty(nm),'Missing TabNames');
names=strtrim(split(string(nm{1}),','));j=find(strcmpi(names,r.hippocampal_tab));assert(isscalar(j),'Hippocampal tab missing or ambiguous');
line=regexp(txt,sprintf('(?m)^ChanList%d=([^\\r\\n]+)',j-1),'tokens','once');assert(~isempty(line),'Hippocampal channel list missing');
tab=str2double(split(string(line{1}),','));assert(numel(tab)>=32&&all(isfinite(tab(1:32))));tab=tab(1:32);
info=fullfile(cfg.infoRoot,[rat '-Info'],'ShankChannels.mat');hpc=zeros(1,numel(shanks));
if isfile(info),q=load(info);else,assert(strcmp(rat,'Rat11'),'Author ShankChannels missing: %s',info);end
for i=1:numel(shanks)
 channels=groups.item(shanks(i)-1).getElementsByTagName('channel');group=zeros(channels.getLength(),1);
 for k=1:numel(group),group(k)=str2double(char(channels.item(k-1).getTextContent));end
 assert(~isempty(group)&&all(ismember(group,tab)),'Shank %d is not fully represented in hippo tab: %s',shanks(i),session);
 if isfile(info),v=q.shankchannels(q.shankchannels(:,1)==shanks(i),2);assert(numel(v)==1);hpc(i)=v;else,hpc(i)=group(1);end
 assert(ismember(hpc(i),group)&&ismember(hpc(i),tab),'Representative channel mismatch for %s',session);
end
if isfile(info),channelSource='author ShankChannels.mat; each contact checked against session XML group and acquisition hippo tab';else,channelSource='first XML contact per configured shank; checked against acquisition hippo tab; proxy, not author representatives';end
% Check session-specific author structure map when the source provides one.
mapFile=fullfile(cfg.infoRoot,[rat '-Info'],'Structures','Hpc.mat');sessionList=fullfile(cfg.infoRoot,[rat '-Info'],[rat '-SessionList']);mapSource='not available';
if isfile(mapFile)&&isfile(sessionList)
 lines=strtrim(splitlines(string(fileread(sessionList))));lines=lines(strlength(lines)>0);
 ids=find(endsWith(lines,"/"+string(session)));assert(isscalar(ids),'Author session index missing or ambiguous: %s',session);
 q=load(mapFile,'Hpc');assert(isfield(q,'Hpc')&&size(q.Hpc,2)>=2,'Invalid author hippocampal map');
 mapped=double(q.Hpc(q.Hpc(:,1)==ids,2))';assert(isequal(sort(mapped),sort(shanks)),'Configured hippocampal shanks differ from author session mapping: %s',session);
 mapSource=mapFile;
end
out=struct('session',session,'hippocampalShanks',shanks,'hippocampalChannels0',hpc,'accelerometerChannels0',accel,'hippocampalTab',char(r.hippocampal_tab),'authorHpcMapping',mapSource,'iniFile',ini,'channelSource',channelSource,'motionSourceNote','configured candidate; identity not independently validated','configFile',configFile,'nChannels',nch);
end
