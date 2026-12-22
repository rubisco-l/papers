function save_bla_hpc_results(sessions, cfg)
% Report matched curves and scalar readouts by session and by equal-weight animal average.
mkdir(fullfile(cfg.output,'rats'));
lfp = table([sessions.name]', [sessions.lfp]', [sessions.lfpBytes]', [sessions.lfpDate]', ...
    [sessions.channel0]', [sessions.lfpFs]', [sessions.spikeFs]', 'VariableNames', ...
    {'session','path','bytes','mtime','channel0','lfp_fs','spike_fs'});
writetable(lfp, fullfile(cfg.output,'lfp_inputs.csv'));
sessionSummary = table();
ratSummary = table();
for k = 1:numel(sessions)
    x = sessions(k);
    out = fullfile(cfg.output,'sessions',x.name);
    sessionSummary = [sessionSummary; export_response(x, out, cfg)];
end
for rat = unique([sessions.rat],'stable')
    s = sessions([sessions.rat]==rat);
    x = s(1);
    x.name = rat;
    x.eligible = sum(vertcat(s.eligible),1);
    x.matched = sum(vertcat(s.matched),1);
    x.ambiguous = sum([s.ambiguous]);
    x.units = sum(vertcat(s.units),1);
    x.spike = mean(cat(5,s.spike),5,'omitnan');
    x.ccg = mean(cat(4,s.ccg),4,'omitnan');
    % Average session-specific relative powers in log units to avoid ADC scale weighting.
    pp = cat(5,s.power);
    pseudo = pp(:,:,:,2,:);
    absolute = pp(:,:,:,1,:);
    x.power = cat(4, 10.^mean(log10(absolute./pseudo),5,'omitnan'), ...
        ones(size(x.power(:,:,:,2))));
    empty = x.matched == 0;
    x.power(:,:,empty,:) = NaN;
    x.preDifference = mean(vertcat(s.preDifference),1,'omitnan');
    x.matchDistance = mean(vertcat(s.matchDistance),1,'omitnan');
    x.matchLagError = mean(vertcat(s.matchLagError),1,'omitnan');
    out = fullfile(cfg.output,'rats',rat);
    mkdir(out);
    detail = export_response(x, out, cfg);
    detail.sessions = sum(vertcat(s.matched)>0,1)';
    ratSummary = [ratSummary; detail];
end
writetable(sessionSummary,fullfile(cfg.output,'session_summary.csv'));
writetable(ratSummary,fullfile(cfg.output,'rat_summary.csv'));
end

function summary = export_response(x, out, cfg)
% Write time-course data, summary metrics and a 3-by-3 response figure for one level.
actual = x.power(:,:,:,1);
control = x.power(:,:,:,2);
db = 10*log10(actual./control);
curve = table();
tf = table();
summary = table();
isAnimal = x.name == x.rat;
bin = x.binTime';
win = abs(bin) < .050;
preWin = win & bin < 0;
postWin = win & bin > 0;
after = bin > .055 & bin < .205;
before = bin < -.055 & bin > -.205;
[tm, hz] = meshgrid(x.time, x.frequency);
for g = 1:3
    label = cfg.group_names(g);
    [fr, ccg] = deal(x.spike(:,:,g,:), x.ccg(:,g,:));
    real = fr(:,:,1,1);
    sham = fr(:,:,1,2);
    c1 = ccg(:,1,1);
    c2 = ccg(:,1,2);
    curve = [curve; table(repmat(label,numel(bin),1), bin*1000, real(:,1), sham(:,1), ...
        real(:,2), sham(:,2), real(:,3), sham(:,3), c1, c2, 'VariableNames', ...
        {'group','lag_ms','spike_actual_hz_per_unit','spike_pseudo_hz_per_unit', ...
        'pyr_actual_hz_per_unit','pyr_pseudo_hz_per_unit','int_actual_hz_per_unit', ...
        'int_pseudo_hz_per_unit','swr_actual_hz','swr_pseudo_hz'})];
    dbG = db(:,:,g);
    if isAnimal
        tf = [tf; table(repmat(label,numel(tm),1),tm(:)*1000,hz(:),dbG(:), ...
            'VariableNames', {'group','lag_ms','frequency_hz','actual_vs_pseudo_db'})];
    else
        a = actual(:,:,g);
        p = control(:,:,g);
        tf = [tf; table(repmat(label,numel(tm),1),tm(:)*1000,hz(:),a(:),p(:),dbG(:), ...
            'VariableNames', {'group','lag_ms','frequency_hz','actual_adc2_per_hz', ...
            'pseudo_adc2_per_hz','actual_vs_pseudo_db'})];
    end
    t50 = abs(x.time) <= .050;
    slow = x.frequency >= 4 & x.frequency <= 12;
    ripple = x.frequency >= 100 & x.frequency <= 200;
    summary = [summary; table(x.name,x.rat,label,x.eligible(g),x.matched(g),x.ambiguous, ...
        x.units(1),x.units(2),x.units(3),x.preDifference(g),x.matchDistance(g), ...
        1000*x.matchLagError(g),mean(real(win,1)),mean(sham(win,1)), ...
        mean(real(win,1)-sham(win,1)),mean(real(preWin,1)-sham(preWin,1)), ...
        mean(real(postWin,1)-sham(postWin,1)),mean(real(win,2)-sham(win,2)), ...
        mean(real(win,3)-sham(win,3)),mean(dbG(slow,t50),'all'), ...
        mean(dbG(ripple,t50),'all'),mean(c1(before)-c2(before)),mean(c1(after)-c2(after)), ...
        'VariableNames', {'level','rat','group','eligible','matched','ambiguous_total', ...
        'units','pyr_units','int_units','pre_spike_difference','match_offset_s', ...
        'match_lag_error_ms','spike_actual_hz_per_unit','spike_pseudo_hz_per_unit', ...
        'spike_difference_hz_per_unit','spike_pre50_difference_hz_per_unit', ...
        'spike_post50_difference_hz_per_unit','pyr_difference_hz_per_unit','int_difference_hz_per_unit', ...
        'lfp_low_db','lfp_ripple_db','outer_ccg_before_difference_hz', ...
        'outer_ccg_after_difference_hz'})];
end
writetable(curve,fullfile(out,'spike_swr_curves.csv'));
writetable(tf,fullfile(out,'lfp_time_frequency.csv'));
draw_response(x, db, out);
end

function draw_response(x, db, out)
% Display all three response measures with matched controls and shared within-figure limits.
fig = figure('Visible','off','Color','w','Position',[30 30 1380 1050]);
closeFig = onCleanup(@() close(fig));
lay = tiledlayout(3,3,'TileSpacing','compact','Padding','compact');
title(lay, x.name + "  |  dorsal hippocampus", 'Interpreter','none','FontSize',16);
rowLabels = ["Isolated BLA", "BLA leads", "HPC leads"];
limit = 4;
cmap = interp1([0 .5 1],[.13 .38 .63; .97 .97 .97; .68 .23 .15],linspace(0,1,129));
for g = 1:3
    nexttile;
    line_overlay(x.binTime, x.spike(:,1,g,1), x.spike(:,1,g,2), g == 1);
    spikeMax = max(x.spike(:,1,g,:),[],'all','omitnan');
    ylabel('Hz / unit');
    if isfinite(spikeMax) && spikeMax > 0, ylim([0 spikeMax*1.08]); end
    title(sprintf('%s  |  %d of %d matched',rowLabels(g),x.matched(g),x.eligible(g)));
    if g == 3, xlabel('Lag (ms)'); end
    nexttile;
    % Surface with explicit frequency coordinates handles unequal spacing between bands.
    surface(x.time*1000,x.frequency,zeros(size(db(:,:,g))),db(:,:,g), 'EdgeColor','none');
    view(2);
    xlim([-500 500]);
    ylim([x.frequency(1) x.frequency(end)]);
    xline(0,':','Color',[.25 .25 .25]);
    ax = gca;
    ax.Color = 'w';
    colormap(ax,cmap);
    clim([-limit limit]);
    cb = colorbar;
    cb.Label.String = 'Actual / pseudo (dB)';
    ylabel('Frequency (Hz)');
    if g == 1, title('LFP time-frequency contrast'); end
    if g == 3, xlabel('Lag (ms)'); end
    nexttile;
    line_overlay(x.binTime, x.ccg(:,g,1), x.ccg(:,g,2), false);
    ccgMax = max(x.ccg(:,g,:),[],'all','omitnan');
    if isfinite(ccgMax) && ccgMax > 0, ylim([0 ccgMax*1.08]); end
    xline(-50,':','Color',[.65 .65 .65]);
    xline(50,':','Color',[.65 .65 .65]);
    ylabel('SWR events / s');
    if g == 1, title('SWR cross-correlogram'); end
    if g == 3, xlabel('Lag (ms)'); end
end
exportgraphics(fig,fullfile(out,'responses.png'),'Resolution',140);
end

function line_overlay(time, observed, pseudo, legendOn)
% Overlay matched actual and pseudo estimates in physical units.
real = plot(time*1000,observed,'Color',[.10 .33 .58],'LineWidth',1.65);
hold on
control = plot(time*1000,pseudo,'--','Color',[.73 .38 .16],'LineWidth',1.35);
xline(0,':','Color',[.4 .4 .4]);
xlim([-500 500]);
box off
if legendOn
    legend([real control],{'Actual','Matched pseudo'},'Location','best','Box','off');
end
end
