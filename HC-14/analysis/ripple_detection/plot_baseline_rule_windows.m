function plot_baseline_rule_windows(run)
% Plot full 60 s and the 29-31 s excerpt at full 1250 Hz sampling.
% These windows and excerpts are for manual QC, not event classification.
cfg=matlab_analysis_config();q=readtable(fullfile(run,'selected_windows.csv'),'TextType','string');[b,a]=butter(3,cfg.band/(cfg.fs/2),'bandpass');
for si=1:numel(cfg.sessions)
 s=cfg.sessions{si};stem=fullfile(cfg.data_root,s(1:5),s,s);xml=xmlread([stem '.xml']);nch=str2double(char(xml.getElementsByTagName('acquisitionSystem').item(0).getElementsByTagName('nChannels').item(0).getTextContent));v=q(q.session==s,:);
 for ep=unique(v.epoch)'
  w=v(v.epoch==ep,:);fig=figure('Visible','off','Position',[100 100 1600 850]);detail=figure('Visible','off','Position',[100 100 1600 850]);
  for j=1:height(w)
   fid=fopen([stem '.lfp'],'r','ieee-le');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));first=round((w.start_s(j)-1)*cfg.fs);assert(fseek(fid,2*(first*nch+w.channel0(j)),'bof')==0);x=double(fread(fid,62*cfg.fs,'*int16',2*(nch-1)));assert(numel(x)==62*cfg.fs);clear cleanup;z=filtfilt(b,a,x);x=x(cfg.fs+1:end-cfg.fs);z=z(cfg.fs+1:end-cfg.fs);t=(0:numel(x)-1)/cfg.fs;
   figure(fig);subplot(height(w),1,j);yyaxis left;plot(t,x,'Color',[.35 .35 .35]);ylabel('raw ADC');yyaxis right;plot(t,z,'Color',[.1 .45 .7]);ylabel('100-200 Hz');title(sprintf('%s: %.0f-%.0f s; burst %d; power %.1f; spread %.1f',w.method(j),w.start_s(j),w.end_s(j),w.burst_proxy(j),w.median_band_power(j),w.power_robust_sd(j)));xlabel('seconds');
   k=t>=29&t<31;figure(detail);subplot(height(w),1,j);yyaxis left;plot(t(k),x(k),'Color',[.35 .35 .35]);ylabel('raw ADC');yyaxis right;plot(t(k),z(k),'Color',[.1 .45 .7]);ylabel('100-200 Hz');title(sprintf('%s: %.0f-%.0f s baseline; excerpt %.0f-%.0f s',w.method(j),w.start_s(j),w.end_s(j),w.start_s(j)+29,w.start_s(j)+31));xlabel('seconds within baseline');
  end
  figure(fig);sgtitle(sprintf('%s epoch %d - full 60 s',s,ep));exportgraphics(fig,fullfile(run,sprintf('%s_epoch%d_windows.png',s,ep)),'Resolution',100);close(fig);figure(detail);sgtitle(sprintf('%s epoch %d - central 2 s',s,ep));exportgraphics(detail,fullfile(run,sprintf('%s_epoch%d_detail.png',s,ep)),'Resolution',100);close(detail)
 end
end
end
