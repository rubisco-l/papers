function [peakHz,lineFlag]=ripple_peak_frequency(x,fs)
% Common raw-LFP 250 ms Hann spectrum; zero padding interpolates the peak.
x=double(x(:));assert(numel(x)>=3&&all(isfinite(x)));x=detrend(x,'linear');n=numel(x);w=.5-.5*cos(2*pi*(0:n-1)'/(n-1));nfft=2^nextpow2(max(2048,n));p=abs(fft(x.*w,nfft)).^2;freq=(0:nfft-1)'*fs/nfft;idx=find(freq>=50&freq<=300);[~,k]=max(p(idx));peakHz=freq(idx(k));lineFlag=any(abs(peakHz-(50:50:300))<=2);
end
