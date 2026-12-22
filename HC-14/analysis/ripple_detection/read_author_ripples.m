function out=read_author_ripples(file)
% Parse author Neuroscope triple events; timestamps converted ms to s.
f=fopen(file);assert(f>=0);c=onCleanup(@()fclose(f));v=textscan(f,'%f %s %s %s');n=numel(v{1});assert(mod(n,3)==0&&all(strcmpi(v{2},'Ripple')));k=1:3:n;assert(all(strcmpi(v{3}(k),'start'))&&all(strcmpi(v{3}(k+1),'peak'))&&all(strcmpi(v{3}(k+2),'stop')));t=v{1}/1000;out=table(t(k),t(k+1),t(k+2),'VariableNames',{'start_s','peak_s','stop_s'});assert(all(out.start_s<=out.peak_s & out.peak_s<=out.stop_s)&&issorted(out.peak_s));
end
