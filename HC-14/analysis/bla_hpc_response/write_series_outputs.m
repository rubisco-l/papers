function write_series_outputs(out,step,sessions,detail,cfg)
% Write uniform session, animal, detailed and primary-effect figure outputs.
writetable(sessions,fullfile(out,'sessions.csv'));
rats = table();
for rat = unique(sessions.rat,'stable')'
    for metric = unique(sessions.metric(sessions.rat==rat),'stable')'
        t = sessions(sessions.rat==rat & sessions.metric==metric,:);
        yes = isfinite(t.estimate);
        reason = "";
        if ~any(yes), reason = "no_eligible_session"; end
        rats = [rats; table(rat,metric,mean(t.estimate(yes)),nnz(yes),height(t), ...
            sum(t.observations(yes)),t.unit(1),reason,'VariableNames', ...
            {'rat','metric','estimate','sessions_used','sessions_screened','observations','unit','reason'})];
    end
end
writetable(rats,fullfile(out,'rats.csv'));
saved = readtable(fullfile(out,'rats.csv'),'TextType','string');
assert(isequal(saved.sessions_used,rats.sessions_used) && ...
    all(abs(saved.estimate-rats.estimate)<1e-10 | ...
        (isnan(saved.estimate) & isnan(rats.estimate))),'Saved animal summary differs');
for field = string(fieldnames(detail))'
    writetable(detail.(field),fullfile(out,field+".csv"));
end

metrics = unique(sessions.metric,'stable');
palette = lines(numel(unique(sessions.rat)));
figureHandle = figure('Visible','off','Color','w','Position',[100 100 max(960,125*numel(metrics)) 490]);
done = onCleanup(@()close(figureHandle));
ax = axes(figureHandle);
hold(ax,'on');
if isscalar(unique(sessions.unit))
    cats = metrics;
else
    cats = cfg.primary(step);
end
animals = unique(sessions.rat,'stable');
for a = 1:numel(animals)
    offset = .22*(a-(numel(animals)+1)/2);
    scatter(ax,NaN,NaN,46,palette(a,:),'filled','DisplayName',animals(a));
    for k = 1:numel(cats)
        use = sessions.rat==animals(a) & sessions.metric==cats(k) & isfinite(sessions.estimate);
        values = sessions.estimate(use);
        scatter(ax,repmat(k+offset,size(values)),values,28,palette(a,:), ...
            'HandleVisibility','off');
        ci = use & isfinite(sessions.ci_low) & isfinite(sessions.ci_high);
        if any(ci)
            at = sessions.estimate(ci);
            errorbar(ax,repmat(k+offset,size(at)),at,max(0,at-sessions.ci_low(ci)), ...
                max(0,sessions.ci_high(ci)-at),'LineStyle','none','Color',palette(a,:), ...
                'HandleVisibility','off');
        end
        r = rats.rat==animals(a) & rats.metric==cats(k) & isfinite(rats.estimate);
        if any(r)
            scatter(ax,k+offset,rats.estimate(r),57,palette(a,:),'filled','HandleVisibility','off');
        end
    end
end
yline(ax,0,':','HandleVisibility','off');
xlim(ax,[.5 numel(cats)+.5]);
xticks(ax,1:numel(cats));
xticklabels(ax,replace(cats,'_',' '));
if numel(cats)>5, xtickangle(ax,25); end
ylabel(ax,sessions.unit(find(sessions.metric==cats(1),1)),'Interpreter','none');
title(ax,cfg.method_dirs(step),'Interpreter','none');
legend(ax,'Location','best');
box(ax,'off');
exportgraphics(figureHandle,fullfile(out,'overview.png'),'Resolution',150);
if isfield(detail,'waveform')
    draw_waveform(detail.waveform,out);
end
end

function draw_waveform(wave,out)
% Plot equal-session matched LFP averages with both conditions on the same scale.
animals = unique(wave.rat,'stable');
fig = figure('Visible','off','Color','w','Position',[100 100 1160 400]);
c = onCleanup(@()close(fig));
tiledlayout(1,numel(animals),'TileSpacing','compact','Padding','compact');
for a = 1:numel(animals)
    t = wave(wave.rat==animals(a),:);
    lag = unique(t.lag_ms);
    actual = mean(reshape(t.actual_adc,numel(lag),[]),2,'omitnan');
    pseudo = mean(reshape(t.pseudo_adc,numel(lag),[]),2,'omitnan');
    ax = nexttile;
    plot(ax,lag,actual,'Color',[.12 .39 .61],'DisplayName','Actual');
    hold(ax,'on');
    plot(ax,lag,pseudo,'--','Color',[.71 .35 .19],'DisplayName','Matched');
    xline(ax,0,':','HandleVisibility','off');
    title(ax,animals(a)); xlabel(ax,'Lag (ms)'); ylabel(ax,'2–20 Hz voltage (ADC)');
    if a==1, legend(ax,'Location','best'); end
end
exportgraphics(fig,fullfile(out,'waveform.png'),'Resolution',150);
end
