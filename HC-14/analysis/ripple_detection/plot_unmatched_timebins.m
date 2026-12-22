function plot_unmatched_timebins(qcDir)
% Descriptive 10-minute NREM rates; omit bins with <30 s valid exposure.
T=readtable(fullfile(qcDir,'time_bins.csv'));fig=figure('Visible','off','Position',[100 100 1500 600]);for ep=1:2,q=T(T.epoch==ep&T.state==3&T.valid_seconds>=30,:);subplot(1,2,ep);x=(q.start_s+q.end_s)/7200;plot(x,q.unmatched_per_h,'o','LineWidth',1.3);hold on;plot(x,q.matched*3600./q.valid_seconds,'o','LineWidth',1.3);xlabel('session time (hours)');ylabel('events per valid NREM hour');title(sprintf('Sleep recording epoch %d',ep));legend('unmatched','matched','Location','best');grid on;end;sgtitle('10-minute bins; only bins with at least 30 s valid NREM');exportgraphics(fig,fullfile(qcDir,'nrem_event_rate_timebins.png'),'Resolution',130);close(fig)
end
