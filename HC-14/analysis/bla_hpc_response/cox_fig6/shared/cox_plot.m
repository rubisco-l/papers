function cox_plot(d,row,out,cfg)
% Save one standardized figure for each completed session and direction.
if isempty(fieldnames(d)) || (row.method==5 && d.blocks<2), return; end
f = figure('Visible','off','Color','w','Position',[0 0 740 430]);
clean = onCleanup(@() close(f));
ink = [.19 .23 .27];
ax = axes(f,'Color','w','XColor',ink,'YColor',ink,'GridColor',[.59 .65 .72]);
hold(ax,'on');
main = [0.10 0.29 0.44];
switch row.method
    case 1
        t = d.axis*1000;
        fill(ax,[t fliplr(t)],[d.ci(1,:) fliplr(d.ci(2,:))], [.81 .86 .90], ...
            'EdgeColor','none','DisplayName','Surrogate 95% interval');
        plot(ax,t,d.real,'Color',main,'DisplayName','Observed','LineWidth',1.35);
        xline(ax,0,':','HandleVisibility','off');
        xlabel(ax,'Time from trigger (ms)');
        ylabel(ax,'Mean-centered LFP (ADC counts)');
        legend(ax,'Location','best','Box','off','TextColor',ink,'Color','white');
    case 2
        yyaxis(ax,'left');
        loglog(ax,d.axis,d.real,'Color',main,'LineWidth',1.25);
        ylabel(ax,'PSD (ADC counts²/Hz)');
        set(ax,'YScale','log','YColor',main);
        yyaxis(ax,'right');
        semilogx(ax,d.axis,d.z,'Color',[.72 .31 .18],'LineWidth',1);
        yline(ax,3,':');
        ylabel(ax,'Surrogate Z');
        set(ax,'YColor',[.63 .24 .14]);
        xlabel(ax,'Frequency (Hz)');
        set(ax,'XScale','log');
    case {3,4}
        t = d.axis*1000;
        imagesc(ax,t,1:numel(cfg.freq),d.z);
        set(ax,'YDir','normal');
        for level=d.contour_levels
            outline(ax,t,1:numel(cfg.freq),d.clusters,level,size(d.z));
        end
        xline(ax,0,':k');
        xlabel(ax,'Time from trigger (ms)');
        ylabel(ax,'LFP frequency (Hz)');
        freq_ticks(ax,cfg.freq,'y');
        cb = colorbar(ax);
        cb.Color = ink;
        cb.Label.String = 'Surrogate Z';
        lim = max(5,min(25,max(abs(d.z),[],'all')));
        clim(ax,[-lim lim]);
        colormap(ax,diverging());
    case 5
        n = numel(cfg.freq);
        h = imagesc(ax,1:n,1:n,d.mean_z);
        h.AlphaData = isfinite(d.mean_z);
        set(ax,'YDir','normal');
        for k=find(d.p<cfg.pac_alpha)
            contour(ax,1:n,1:n,double(d.labels==k),[.5 .5],'k','LineWidth',1.15);
        end
        freq_ticks(ax,cfg.freq,'x');
        freq_ticks(ax,cfg.freq,'y');
        xlabel(ax,'Phase frequency (Hz)');
        ylabel(ax,'Amplitude frequency (Hz)');
        cb = colorbar(ax);
        cb.Color = ink;
        cb.Label.String = 'Mean dPAC Z';
        lim = max(1,max(abs(d.mean_z),[],'all','omitnan'));
        clim(ax,[-lim lim]);
        colormap(ax,diverging());
end
title(ax,row.session+"   "+replace(row.direction,"_to_"," → "),'Interpreter','none','Color',ink);
grid(ax,'on');
box(ax,'off');
set(ax,'TickDir','out','FontSize',10);
exportgraphics(f,fullfile(out,row.session+"_"+row.direction+".png"),'Resolution',115,'BackgroundColor','white');
end

function outline(ax,x,y,clusters,level,sz)
% Outline only clusters satisfying the minimum extent at this Z level.
for polarity=[1 -1]
    rows = clusters.level==level & clusters.sign==polarity;
    if ~any(rows), continue; end
    mask = zeros(sz);
    mask(vertcat(clusters.indices{rows})) = 1;
    color = 'k';
    if polarity<0, color = 'w'; end
    contour(ax,x,y,mask,[.5 .5],color,'LineWidth',.65);
end
end

function freq_ticks(ax,f,dim)
% Label a log-spaced sample grid with readable frequencies.
values = [.5 1 2 4 8 16 32 64 128 200];
ix = interp1(log(f),1:numel(f),log(values),'linear','extrap');
set(ax,[dim 'tick'],ix,[dim 'ticklabel'],compose('%g',values));
end

function m=diverging()
% Interpolate between low, zero and high map colors.
m=interp1([0 .5 1],[.11 .31 .54; .98 .98 .96; .68 .19 .12],linspace(0,1,255));
end
