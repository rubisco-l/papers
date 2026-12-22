function save_bla_hpc_followup(units, folds, kernels, events, features, output)
% Save granular data, equal-session animal summaries and one diagnostic plot per method.
uPath = fullfile(output,'unit_modulation');
gPath = fullfile(output,'spike_glm');
fPath = fullfile(output,'bla_event_features');
mkdir(uPath);
mkdir(gPath);
mkdir(fPath);
writetable(units,fullfile(uPath,'units.csv'));
use = units(isfinite(units.post_minus_pre_hz),:);
u = groupsummary(use,{'session','rat','group','cell_type'},'mean','post_minus_pre_hz');
uAll = groupsummary(use,{'session','rat','group'},'mean','post_minus_pre_hz');
uAll.cell_type = zeros(height(uAll),1);
u = [u; uAll(:,u.Properties.VariableNames)];
u = renamevars(u,{'GroupCount','mean_post_minus_pre_hz'},{'units','post_minus_pre_hz'});
ur = groupsummary(u,{'rat','group','cell_type'},'mean','post_minus_pre_hz');
writetable(u,fullfile(uPath,'sessions.csv'));
writetable(ur,fullfile(uPath,'rats.csv'));

writetable(folds,fullfile(gPath,'folds.csv'));
writetable(kernels,fullfile(gPath,'lag_coefficients.csv'));
g = groupsummary(folds,{'session','rat','mode'},'sum',{'bins','spikes','base_ll','full_ll'});
g.bits_per_spike = (g.sum_full_ll-g.sum_base_ll) ./ (g.sum_spikes*log(2));
g.bits_per_1000_bins = (g.sum_full_ll-g.sum_base_ll) ./ (g.sum_bins*log(2)) * 1000;
gr = groupsummary(g,{'rat','mode'},'mean',{'bits_per_spike','bits_per_1000_bins'});
writetable(g,fullfile(gPath,'sessions.csv'));
writetable(gr,fullfile(gPath,'rats.csv'));

writetable(events,fullfile(fPath,'events.csv'));
writetable(features,fullfile(fPath,'sessions.csv'));
fr = groupsummary(features(isfinite(features.hz_per_within_segment_sd),:), ...
    {'rat','group','feature'},'mean','hz_per_within_segment_sd');
writetable(fr,fullfile(fPath,'rats.csv'));

key = u.group==1 & u.cell_type>0;
unitLabels = ["Pyramidal","Interneuron"];
overview(u(key,:),ur(ur.group==1 & ur.cell_type>0,:), ...
    'cell_type','post_minus_pre_hz','Isolated BLA | matched firing-rate contrast', ...
    'Post-minus-pre difference (Hz / unit)',unitLabels,fullfile(uPath,'responses.png'));
overview(g,gr,'mode','bits_per_spike','Increment from BLA terms | held-out NREM', ...
    'Held-out gain (bits / spike)',strings(0),fullfile(gPath,'prediction_gain.png'));
overview(features(features.group==1,:),fr(fr.group==1,:), ...
    'feature','hz_per_within_segment_sd','Isolated BLA | event-feature associations', ...
    'HC contrast slope (Hz / feature SD)',strings(0),fullfile(fPath,'event_features.png'));
end

function overview(sessions, rats, key, metric, heading, yLabel, labels, out)
% Show session values and equal-session animal means with a fixed zero reference.
figureHandle = figure('Visible','off','Color','w','Position',[100 100 960 480]);
closeFig = onCleanup(@() close(figureHandle));
ax = axes(figureHandle);
hold(ax,'on');
categories = unique(sessions.(key),'stable');
if isempty(labels)
    labels = replace(string(categories),'_',' ');
end
animals = unique(sessions.rat,'stable');
palette = lines(numel(animals));
legendHandles = gobjects(numel(animals),1);
for j = 1:numel(animals)
    offset = .22*(j-(numel(animals)+1)/2);
    legendHandles(j) = scatter(ax,NaN,NaN,64,palette(j,:),'filled','DisplayName',animals(j));
    for k = 1:numel(categories)
        select = sessions.rat==animals(j) & sessions.(key)==categories(k);
        v = sessions.(metric)(select);
        scatter(ax,repmat(k+offset,size(v)),v,30,palette(j,:),'MarkerEdgeAlpha',.7);
        r = rats.rat==animals(j) & rats.(key)==categories(k);
        y = rats.(['mean_' metric])(r);
        scatter(ax,repmat(k+offset,size(y)),y,58,palette(j,:),'filled');
    end
end
yline(ax,0,':','Color',[.38 .38 .38]);
xlim(ax,[.5 numel(categories)+.5]);
xticks(ax,1:numel(categories));
xticklabels(ax,labels);
ylabel(ax,yLabel);
title(ax,heading);
legend(ax,legendHandles,'Location','best');
box(ax,'off');
exportgraphics(figureHandle,out,'Resolution',150);
end
