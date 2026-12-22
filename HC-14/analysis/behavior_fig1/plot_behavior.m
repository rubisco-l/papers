function plot_behavior(data,current,previous,events,laps,score,epoch,profile,out,cfg)
% Session-level Fig. 1 panels and event-clock quality-control plots.
colors = [0.16 0.42 0.68; 0.18 0.20 0.24; 0.76 0.25 0.19];
danger = [0.75 0.23 0.20];
old = [0.30 0.52 0.77];
phases = ["Pre-run" "Training" "Post-run"];
f = figure('Visible','off','Color','w','Position',[60 60 1240 720]);
layout = tiledlayout(f,2,6,'TileSpacing','compact','Padding','compact');
title(layout,data.session + "  |  Linear-track behavior",'FontWeight','bold');
span = [min(data.ends)-6 max(data.ends)+6];
for phase = 1:3
    ax = nexttile(layout,phase*2-1,[1 2]);
    hold(ax,'on');
    e = data.epoch(phase);
    title(ax,"A  "+phases(phase),'FontWeight','bold');
    if isempty(e.t)
        text(ax,0.5,0.5,'No recorded pre-run','Units','normalized','HorizontalAlignment','center');
        axis(ax,'off');
        continue
    end
    elapsed = (e.end-e.start)/60;
    if current.valid
        drawZone(ax,[0 elapsed],current.x,current.direction,cfg.zoneCm,danger,false);
    end
    if previous.valid
        drawZone(ax,[0 elapsed],previous.x,previous.direction,cfg.zoneCm,old,false);
    end
    plot(ax,(e.t-e.start)/60,e.x,'Color',[0.23 0.26 0.30],'LineWidth',0.5);
    if phase == 2
        scatter(ax,events.run_time_s/60,events.event_x_cm,12,danger,'filled');
    end
    inEpoch = data.rewardTime >= e.start & data.rewardTime < e.end;
    rewardX = mean(data.ends)+data.rewardSide(inEpoch)*diff(data.ends)/2;
    scatter(ax,(data.rewardTime(inEpoch)-e.start)/60,rewardX,10, ...
        [0.14 0.50 0.31],'^','filled');
    xlim(ax,[0 elapsed]);
    ylim(ax,span);
    xlabel(ax,'Minutes in phase');
    if phase == 1, ylabel(ax,'Track position (cm)'); end
    style(ax);
end

ax = nexttile(layout,7,[1 2]);
hold(ax,'on');
if current.valid
    plot(ax,1:3,epoch.current_zone_cm_s,'-o','Color',danger,'LineWidth',1.6, ...
        'MarkerFaceColor',danger,'DisplayName','Current zone');
end
if previous.valid
    plot(ax,1:3,epoch.previous_zone_cm_s,'-o','Color',old,'LineWidth',1.6, ...
        'MarkerFaceColor',old,'DisplayName','Previous zone');
end
if current.valid || previous.valid
    legend(ax,'Location','best','Box','off');
else
    text(ax,0.5,0.5,'No verified danger-zone location','Units','normalized', ...
        'HorizontalAlignment','center');
end
set(ax,'XTick',1:3,'XTickLabel',phases,'XLim',[0.8 3.2]);
ylabel(ax,'Mean speed (cm/s)');
title(ax,'B  Danger-zone speed');
style(ax);

ax = nexttile(layout,9);
hold(ax,'on');
if any(isfinite(epoch.R))
    yline(ax,0,':','Color',[0.5 0.5 0.5]);
    plot(ax,1:3,epoch.R,'-o','Color',[0.14 0.44 0.31],'LineWidth',1.6);
else
    text(ax,0.5,0.5,["Ratio" "unavailable"]','Units','normalized', ...
        'HorizontalAlignment','center');
end
set(ax,'XTick',1:3,'XTickLabel',["Pre" "Run" "Post"],'XLim',[0.7 3.3]);
ylabel(ax,'Velocity ratio');
title(ax,'B  Ratio R');
style(ax);

ax = nexttile(layout,10,[1 3]);
drawSpeedCurves(ax,data,profile,current,cfg,span,"puff",colors,phases,danger);
title(ax,'C  Speed in the puff direction');
exportgraphics(f,fullfile(out,"fig1_behavior.png"),'Resolution',cfg.figureResolution);
close(f);

f = figure('Visible','off','Color','w','Position',[60 60 1240 680]);
layout = tiledlayout(f,2,3,'TileSpacing','compact','Padding','compact');
title(layout,sprintf('%s  |  %.0f events, %d independent groups, %d used', ...
    data.session,current.count,current.groups,current.support),'FontWeight','bold');
ax = nexttile(layout);
hold(ax,'on');
scatter(ax,events.run_time_s/60,events.event_x_cm,26,[0.52 0.55 0.60],'filled');
p = events.used_for_estimate;
scatter(ax,events.run_time_s(p)/60,events.event_x_cm(p),29,danger,'filled');
if isfinite(current.x)
    yline(ax,current.x,'--','Color',danger);
end
xlabel(ax,'Minutes in training');
ylabel(ax,'Position at pulse (cm)');
title(ax,'A  Air-puff locations');
style(ax);

ax = nexttile(layout);
hold(ax,'on');
e = data.epoch(2);
grid = (-round(cfg.qcWindowS*data.fs):round(cfg.qcWindowS*data.fs))/data.fs;
for j = 1:height(events)
    x = interp1(e.t,e.x,events.event_s(j)+grid);
    color = [0.80 0.81 0.83];
    if events.used_for_estimate(j), color = danger; end
    if current.valid
        x = current.direction*(x-current.x);
    end
    plot(ax,grid,x,'Color',color,'LineWidth',0.8);
end
xline(ax,0,':');
if current.valid, yline(ax,0,':'); end
xlabel(ax,'Seconds from recorded puff');
if current.valid
    ylabel(ax,'Position relative to puff (cm)');
else
    ylabel(ax,'Track position (cm)');
end
title(ax,'B  Position around each event');
style(ax);

ax = nexttile(layout);
hold(ax,'on');
complete = laps.outcome == "complete";
run = laps.epoch == "run" & complete & laps.is_puff_direction;
scatter(ax,(laps.start_s(run)-e.start)/60,laps.anticipatory_mean_cm_s(run), ...
    29,danger,'filled');
if ~isempty(events), xline(ax,events.run_time_s(1)/60,':','First puff'); end
xlabel(ax,'Minutes in training');
ylabel(ax,'Anticipatory speed (cm/s)');
title(ax,'C  Training passages');
style(ax);

ax = nexttile(layout);
hold(ax,'on');
ice = [0.25 0.50 0.63];
for phase = [1 3]
    center = 1 + (phase==3);
    for risk = [true false]
        eligible = laps.epoch == data.epoch(phase).name & complete & ...
            laps.is_puff_direction == risk & isfinite(laps.current_zone_mean_cm_s);
        dx = 0.14*(1-2*risk);
        color = ice;
        if risk, color = danger; end
        scatter(ax,repmat(center+dx,nnz(eligible),1),laps.current_zone_mean_cm_s(eligible), ...
            20,color,'MarkerEdgeAlpha',0.48);
        chosen = eligible & laps.used_for_S;
        if ~isfinite(score.S_cm_s), chosen = eligible & laps.used_for_exploratory_S; end
        scatter(ax,repmat(center+dx,nnz(chosen),1),laps.current_zone_mean_cm_s(chosen), ...
            27,color,'filled');
    end
end
set(ax,'XTick',1:2,'XTickLabel',phases([1 3]),'XLim',[0.65 2.35]);
ylabel(ax,'Danger-zone speed (cm/s)');
if isfinite(score.S_cm_s)
    title(ax,sprintf('D  Matched laps | S = %.1f cm/s',score.S_cm_s));
elseif isfinite(score.exploratory_S_2_laps_cm_s)
    title(ax,sprintf('D  Two-lap estimate | %.1f cm/s',score.exploratory_S_2_laps_cm_s));
else
    title(ax,'D  No matched score');
end
subtitle(ax,'Red = puff direction, blue = reverse');
style(ax);
ax = nexttile(layout,5,[1 2]);
drawSpeedCurves(ax,data,profile,current,cfg,span,"reverse",colors,phases,danger);
title(ax,'E  Speed in the reverse direction');
exportgraphics(f,fullfile(out,"alignment_and_laps.png"),'Resolution',cfg.figureResolution);
close(f);
end

function drawSpeedCurves(ax,data,profile,current,cfg,span,direction,colors,phases,danger)
hold(ax,'on');
if ~current.valid
    text(ax,0.5,0.5,'Puff location did not pass verification','Units','normalized', ...
        'HorizontalAlignment','center');
    axis(ax,'off');
    return
end
scale = diff(data.limits);
for phase = 1:3
    p = profile(profile.epoch == data.epoch(phase).name & profile.direction == direction,:);
    if any(isfinite(p.speed_cm_s))
        plot(ax,p.position_cm/scale,p.speed_cm_s,'Color',colors(phase,:), ...
            'LineWidth',1.7,'DisplayName',phases(phase));
    end
end
drawZone(ax,ylim(ax),0,1,cfg.zoneCm/scale,danger,true);
xline(ax,0,'--','Color',danger,'HandleVisibility','off');
legend(ax,'Location','best','Box','off');
xlim(ax,sort(current.direction*(span-current.x))/scale);
xlabel(ax,'Normalized position relative to puff');
ylabel(ax,'Mean speed (cm/s)');
style(ax);
end

function drawZone(ax,axisRange,distal,direction,width,color,vertical)
zone = sort([distal-direction*width,distal]);
z = zone([1 2 2 1]);
y = axisRange([1 1 2 2]);
if vertical
    h = patch(ax,z,y,color,'FaceAlpha',0.12,'EdgeColor','none','HandleVisibility','off');
    uistack(h,'bottom');
else
    patch(ax,y,z,color,'FaceAlpha',0.12,'EdgeColor','none','HandleVisibility','off');
end
end

function style(ax)
set(ax,'Box','off','TickDir','out','FontSize',10,'Layer','top');
end
