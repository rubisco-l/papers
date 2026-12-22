function plot_score_comparison(scores,sensitivity,out,cfg)
% Compare continuous scores and the planned sensitivity checks.
f = figure('Visible','off','Color','w','Position',[80 80 970 445]);
layout = tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
title(layout,'Learning scores by session','FontWeight','bold');
x = 1:height(scores);
color = [0.16 0.35 0.55];
ax = nexttile(layout);
hold(ax,'on');
yline(ax,0,':','Color',[0.45 0.45 0.45]);
for j = x
    include = sensitivity.session == scores.session(j) & ~startsWith(sensitivity.method,"exploratory");
    v = sensitivity.S_cm_s(include);
    v = v(isfinite(v));
    scatter(ax,repmat(j,numel(v),1),v,25,[0.55 0.65 0.74], ...
        'MarkerEdgeAlpha',0.65);
end
scatter(ax,x,scores.S_cm_s,56,color,'filled');
scatter(ax,x,scores.exploratory_S_2_laps_cm_s,42,color,'d');
ylabel(ax,'S (cm/s)');
title(ax,'Direction-specific slowing');
subtitle(ax,'Filled = main, circles = sensitivity, diamond = 2 laps');
set(ax,'XTick',x,'XTickLabel',scores.session,'XLim',[0.6 height(scores)+0.4], ...
    'Box','off','TickDir','out');

ax = nexttile(layout);
hold(ax,'on');
yline(ax,0,':','Color',[0.45 0.45 0.45]);
scatter(ax,x,scores.delta_R,56,[0.18 0.47 0.34],'filled');
ylabel(ax,'Post-run minus pre-run R');
title(ax,'Change in original speed ratio');
subtitle(ax,'Blank positions indicate unavailable values');
set(ax,'XTick',x,'XTickLabel',scores.session,'XLim',[0.6 height(scores)+0.4], ...
    'Box','off','TickDir','out');
if height(scores) > 4
    for a = findall(f,'Type','axes')'
        xtickangle(a,40);
    end
end
exportgraphics(f,fullfile(out,"score_comparison.png"),'Resolution',cfg.figureResolution);
close(f);
end
