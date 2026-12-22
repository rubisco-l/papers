function plot_batch(T,out)
% Four panels: author vs recalculated, same selected cells.
set(groot,'defaultAxesColor','w','defaultAxesXColor','k','defaultAxesYColor','k','defaultTextColor','k');
assert(height(T)>0);fig=figure('Visible','off','Color','w','Position',[50 50 1500 1300]);cols=[.63 .63 .63;.91 .36 .13;.12 .30 .72];names={'Other','Pyramidal','Interneuron'};xbins=logspace(-3,2,51); rows={'Author StatesFR','Recomputed Buzcode'}; types={'NREM','REM'};xfields={'author_wake_hz','wake_hz'};yf={{'author_nrem_hz','author_rem_hz'},{'nrem_hz','rem_hz'}};excluded=zeros(2,2);outside=excluded;
for ri=1:2,for ci=1:2
 x=T.(xfields{ri});y=T.(yf{ri}{ci});v=isfinite(x)&isfinite(y)&x>0&y>0;excluded(ri,ci)=sum(~v);outside(ri,ci)=sum(v&(x<.001|x>100|y<.001|y>100));left=.085+(ci-1)*.48;bottom=.59-(ri-1)*.46;w=.305;h=.29;
 ax=axes(fig,'Position',[left bottom w h]);hold(ax,'on');handles=gobjects(3,1);
 for k=0:2,sel=v&T.cell_type==k;handles(k+1)=scatter(ax,x(sel),y(sel),13,cols(k+1,:),'filled','MarkerFaceAlpha',.7);end
 plot(ax,[.001 100],[.001 100],'-','Color',[.65 .22 .22],'LineWidth',.8);set(ax,'XScale','log','YScale','log','XLim',[.001 100],'YLim',[.001 100],'FontSize',9,'TickDir','out');xlabel(ax,'Wake firing rate (Hz)');ylabel(ax,[types{ci} ' firing rate (Hz)']);
 if ri==1&&ci==1,counts=arrayfun(@(k)sum(T.cell_type==k),0:2);leg=cellfun(@(s,n)sprintf('%s (n=%d)',s,n),names,num2cell(counts),'UniformOutput',false);legend(ax,handles,leg,'Location','northwest','FontSize',7,'Box','off','TextColor','k');end
 top=axes(fig,'Position',[left bottom+h+.008 w .065]);hold(top,'on');side=axes(fig,'Position',[left+w+.008 bottom .065 h]);hold(side,'on');
 for k=0:2,sel=v&T.cell_type==k;if ~any(sel),continue;end;histogram(top,x(sel),xbins,'FaceColor',cols(k+1,:),'FaceAlpha',.4,'EdgeColor',cols(k+1,:));histogram(side,y(sel),xbins,'Orientation','horizontal','FaceColor',cols(k+1,:),'FaceAlpha',.4,'EdgeColor',cols(k+1,:));end
 set(top,'XScale','log','XLim',[.001 100],'XTickLabel',[],'FontSize',7);ylabel(top,'Cells');title(top,[rows{ri} ' · ' types{ci}],'FontWeight','normal','Color','k');set(side,'YScale','log','YLim',[.001 100],'YTickLabel',[],'FontSize',7);xl=xlim(side);upper=max(1,floor(xl(2)));xticks(side,unique([max(1,round(upper/2)) upper]));xlabel(side,'Cells');
end,end
annotation(fig,'textbox',[.1 .97 .8 .025],'String',sprintf('Rat08 + Rat10 · QC-passing sessions · %d cells',height(T)),'EdgeColor','none','HorizontalAlignment','center','FontSize',14,'FontWeight','bold','Color','k');
exportgraphics(fig,fullfile(out,'fig2c_author_vs_recomputed.png'),'Resolution',180);exportgraphics(fig,fullfile(out,'fig2c_author_vs_recomputed.pdf'),'ContentType','vector');close(fig);
summary=struct('cells',height(T),'perRat',struct('rat08',sum(T.rat==8),'rat10',sum(T.rat==10)),'perType',struct('other',sum(T.cell_type==0),'pyramidal',sum(T.cell_type==1),'interneuron',sum(T.cell_type==2)),'excludedForLogScale',excluded,'positiveOutsideAxis',outside);
for k={'wake','nrem','rem'},s=k{1};a=T.(['author_' s '_hz']);b=T.([s '_hz']);valid=isfinite(a)&isfinite(b)&a>0;summary.([s '_median_relative_error'])=median(abs(a(valid)-b(valid))./a(valid));end
f=fopen(fullfile(out,'figure_summary.json'),'w');fwrite(f,jsonencode(summary,PrettyPrint=true));fclose(f);
end
