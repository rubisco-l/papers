function summarize_batch(scores,epochs,profiles,out,cfg)
% Compare paired probe epochs without pooling laps or treating rats as replicates of sessions.
metrics = ["current_zone_cm_s", "upstream_same_direction_cm_s", ...
    "danger_crossing_median_s", "paused_approaches_pct", ...
    "track_traversal_median_cm_s", "traversals_per_min", "turns_before_puff_pct"];
titles = ["Danger-zone speed","Upstream speed", ...
    "Danger-zone crossing time","Approaches with a pause", ...
    "Complete-traversal speed","Complete traversals"];
units = ["cm/s","cm/s","seconds","% of observed approaches","cm/s","traversals/min"];
[present,pre] = ismember(scores.session,epochs.session(epochs.epoch=="prerun"));
assert(all(present));
before = epochs(epochs.epoch=="prerun",:);
before = before(pre,:);
[present,post] = ismember(scores.session,epochs.session(epochs.epoch=="postrun"));
assert(all(present));
after = epochs(epochs.epoch=="postrun",:);
after = after(post,:);

animals = extractBefore(scores.session,"-");
changes = table(scores.session,animals,'VariableNames',{'session','animal'});
for j = 1:numel(metrics)
    name = metrics(j);
    changes.("pre_"+name) = before.(name);
    changes.("post_"+name) = after.(name);
    changes.("post_minus_pre_"+name) = after.(name)-before.(name);
end
changes.danger_crossings_pre = before.danger_crossings_n;
changes.danger_crossings_post = after.danger_crossings_n;
changes.pause_opportunities_pre = before.pause_opportunities_n;
changes.pause_opportunities_post = after.pause_opportunities_n;
changes.turn_opportunities_pre = before.entered_danger_puff_dir;
changes.turn_opportunities_post = after.entered_danger_puff_dir;
changes.S_cm_s = scores.S_cm_s;
changes.delta_R = scores.delta_R;
writetable(changes,fullfile(out,"behavior_changes.csv"));

names = unique(animals,'stable');
summarize = ["post_minus_pre_"+metrics "S_cm_s" "delta_R"];
rows = table('Size',[0 6], ...
    'VariableTypes',{'string','string','double','double','double','double'}, ...
    'VariableNames',{'animal','metric','valid_sessions','median','minimum','maximum'});
for a = names'
    for metric = summarize
        v = changes.(metric)(animals==a);
        v = v(isfinite(v));
        lo = NaN;
        hi = NaN;
        if ~isempty(v)
            lo = min(v);
            hi = max(v);
        end
        rows(end+1,:) = {a,metric,numel(v),median(v),lo,hi};
    end
end
writetable(rows,fullfile(out,"animal_summary.csv"));

f = figure('Visible','off','Color','w','Position',[40 40 1300 770]);
layout = tiledlayout(f,2,3,'TileSpacing','compact','Padding','compact');
title(layout,'Running behavior before and after training','FontWeight','bold');
subtitle(layout,'Each line is one session. Only complete pre/post pairs are plotted.');
palette = [0.30 0.40 0.53; 0.08 0.49 0.44; 0.77 0.32 0.17];
for j = 1:numel(titles)
    ax = nexttile(layout);
    hold(ax,'on');
    v = [before.(metrics(j)) after.(metrics(j))];
    pairs = all(isfinite(v),2);
    for a = 1:numel(names)
        col = palette(a,:);
        plot(ax,NaN,NaN,'-o','Color',col,'MarkerFaceColor',col,'DisplayName',names(a));
        for k = find(pairs & animals == names(a))'
            plot(ax,[1 2],v(k,:),'-o','Color',col,'MarkerFaceColor',col, ...
                'MarkerSize',4,'LineWidth',1.15,'HandleVisibility','off');
        end
    end
    if j == 1, legend(ax,'Location','best','Box','off'); end
    title(ax,sprintf('%s (%d pairs)',titles(j),nnz(pairs)));
    ylabel(ax,units(j));
    set(ax,'XTick',[1 2],'XTickLabel',["Pre-run" "Post-run"],'XLim',[0.75 2.25], ...
        'Box','off','TickDir','out','FontSize',10,'Layer','top');
    if j == 4
        observed = v(pairs,:);
        ylim(ax,[-2 min(102,max([30;observed(:)+5]))]);
    end
    grid(ax,'on');
    ax.XGrid = 'off';
end
exportgraphics(f,fullfile(out,"behavior_overview.png"),'Resolution',cfg.figureResolution);
close(f);
writetable(profiles,fullfile(out,"speed_profiles.csv"));
plotSpatialChanges(profiles,scores,names,palette,out,cfg);
end

function plotSpatialChanges(profiles,scores,animals,colors,out,cfg)
f = figure('Visible','off','Color','w','Position',[50 50 1200 500]);
layout = tiledlayout(f,1,2,'TileSpacing','compact','Padding','compact');
title(layout,'Where running speed changed after training','FontWeight','bold');
subtitle(layout,'Post-run minus pre-run. Each line is one session.');
directions = ["puff" "reverse"];
titles = ["Air-puff direction" "Reverse direction"];
axesList = gobjects(1,2);
for j = 1:2
    ax = nexttile(layout);
    axesList(j) = ax;
    hold(ax,'on');
    xline(ax,0,':','Color',[0.45 0.45 0.45],'HandleVisibility','off');
    yline(ax,0,':','Color',[0.45 0.45 0.45],'HandleVisibility','off');
    nPairs = 0;
    for k = 1:height(scores)
        t = profiles(profiles.session == scores.session(k) & ...
            profiles.direction == directions(j),:);
        p = t(t.epoch == "prerun",:);
        q = t(t.epoch == "postrun",:);
        if isempty(p) || isempty(q), continue, end
        assert(isequal(p.position_cm,q.position_cm));
        d = q.speed_cm_s-p.speed_cm_s;
        if ~any(isfinite(d)), continue, end
        a = find(animals == extractBefore(scores.session(k),"-"),1);
        plot(ax,p.position_cm,d,'Color',colors(a,:),'LineWidth',1.1,'HandleVisibility','off');
        nPairs = nPairs+1;
    end
    for a = 1:numel(animals)
        plot(ax,NaN,NaN,'Color',colors(a,:),'LineWidth',1.4,'DisplayName',animals(a));
    end
    title(ax,sprintf('%s (%d pairs)',titles(j),nPairs));
    xlabel(ax,'Position relative to air puff (cm)');
    ylabel(ax,'Speed change (cm/s)');
    set(ax,'Box','off','TickDir','out','Layer','top','FontSize',10);
end
linkaxes(axesList,'xy');
for ax = axesList
    y = ylim(ax);
    h = patch(ax,[-cfg.zoneCm 0 0 -cfg.zoneCm],y([1 1 2 2]),[0.77 0.32 0.17], ...
        'FaceAlpha',0.10,'EdgeColor','none','HandleVisibility','off');
    uistack(h,'bottom');
end
legend(axesList(1),'Location','best','Box','off');
exportgraphics(f,fullfile(out,"speed_profile_changes.png"),'Resolution',cfg.figureResolution);
close(f);
end
