function report_wait
out='result/bla_hpc_response/swr_wait_time_shuffle_20261216_01';
D=load(fullfile(out,'draws.mat')); N=D.N; ms=D.ms; matched=D.matched; realP=D.realP;
session=readtable(fullfile(out,'manifest.csv'),'TextType','string').names;
rat=extractBefore(session,'-'); S=table(); R=table(); C=table();
for w=1:3
 x=realP(:,w); y=matched(:,w); z=mean(N(:,:,w),2); d=x-z;
 S=[S;table(session,rat,D.count,repmat(ms(w),18,1),x,y,z,x-y,d,tail(x,N(:,:,w)), ...
 'VariableNames',{'session','rat','pairs','ms','real','matched','shuffle','matched_delta','shuffle_delta','shuffle_p'})];
end
writetable(S,fullfile(out,'sessions.csv'))
for n=[18 17]
 use=session~="Rat08-20130712" | n==18;
 for method=["matched","shuffle"]
  rows=table();
  for w=1:3
   a=S(S.ms==ms(w)&(S.session~="Rat08-20130712"|n==18),:);
   v=a.(method+"_delta"); v(abs(v)<1e-12)=0;
   u=v(v~=0); ranks=tiedrank(round(abs(u),12)); sums=0;
   for k=1:numel(u), sums=[sums;sums+ranks(k)]; end
   p=mean(abs(2*sums-sum(ranks))>=abs(2*sum(ranks(u>0))-sum(ranks)));
   g=NaN;
   if method=="shuffle", g=tail(mean(a.real),mean(N(use,:,w),1)); end
   rows=[rows;table(n,method,ms(w),sum(v<0),sum(v==0),sum(v>0),median(v),mean(v),p,g, ...
    'VariableNames',{'n','method','ms','down','zero','up','median','average','p','group_p'})];
   for r=unique(a.rat)'
    t=v(a.rat==r);
    R=[R;table(n,method,ms(w),r,numel(t),mean(t),median(t),'VariableNames',{'n','method','ms','rat','sessions','average','median'})];
   end
  end
  [rows.bh,rows.holm]=adjust(rows.p);
  [rows.group_bh,rows.group_holm]=adjust(rows.group_p);
  C=[C;rows];
 end
end
writetable(C,fullfile(out,'comparison.csv')); writetable(R,fullfile(out,'rats.csv'))
end
function p=tail(x,Y)
p=min(1,2*(1+min(sum(Y<=x+1e-12,2),sum(Y>=x-1e-12,2)))/(size(Y,2)+1));
end
function [b,h]=adjust(p)
b=p; h=p; if any(isnan(p)), return; end
[x,i]=sort(p); b(i)=min(1,flipud(cummin(flipud(x.*3./(1:3)')))); h(i)=min(1,cummax(x.*(3:-1:1)'));
end
