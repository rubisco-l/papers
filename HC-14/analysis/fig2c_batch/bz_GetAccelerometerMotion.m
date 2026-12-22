function motion=bz_GetAccelerometerMotion(basePath,channels,varargin)
% Compatibility adapter for SleepScoreMaster; not a Buzcode original.
p=inputParser; addParameter(p,'OutputSampFreq',2); parse(p,varargin{:}); outFs=p.Results.OutputSampFreq;
[~,base]=fileparts(basePath); xml=xmlread(fullfile(basePath,[base '.xml']));
fs=str2double(char(xml.getElementsByTagName('lfpSamplingRate').item(0).getTextContent)); nch=str2double(char(xml.getElementsByTagName('nChannels').item(0).getTextContent));
assert(all(channels>=0 & channels<nch) && numel(unique(channels))==3,'Invalid 0-based accelerometer channels'); assert(mod(fs,outFs)==0);
lfp=fullfile(basePath,[base '.lfp']); d=dir(lfp); ns=d.bytes/(2*nch); assert(ns==floor(ns)); per=fs/outFs; nbin=floor(ns/per); blockBins=120; values=zeros(nbin,1);
fid=fopen(lfp,'r','ieee-le'); assert(fid>0); cleanup=onCleanup(@()fclose(fid));
for k=1:blockBins:nbin
 n=min(blockBins,nbin-k+1); x=fread(fid,[nch,n*per],'*int16'); assert(size(x,2)==n*per);
 a=reshape(double(x(channels+1,:)),numel(channels),per,n); values(k:k+n-1)=reshape(sum(var(a,0,2),1),[],1);
end
clear cleanup
motion=struct('detectorName','Accelerometer','OutputSampFreq',outFs,'timestamps',((0:nbin-1)'+.5)/outFs,'data_var',log1p(values),'variance_raw',values,'channels0',channels,'inputSamplingHz',fs,'description','log1p of sum of three axis within-bin sample variances; raw ADC counts not calibrated; log transform corrects skew');
save(fullfile(basePath,[base '.AccelerometerMotion.adapter.mat']),'motion');
end
