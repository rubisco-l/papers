function report_swr29
addpath('analysis/bla_hpc_response/peth_prepost_29sessions')
out='result/bla_hpc_response/swr_29sessions';
D=load(fullfile(out,'draws.mat')); N=D.N; ms=D.ms; matched=D.matched; realP=D.realP;
session=readtable(fullfile(out,'manifest.csv'),'TextType','string').names;
rat=extractBefore(session,'-'); S=table(); R=table(); C=table();
for w=1:3
 x=realP(:,w); y=matched(:,w); z=mean(N(:,:,w),2); d=x-z;
 S=[S;table(session,rat,D.count,repmat(ms(w),29,1),x,y,z,x-y,d,tail(x,N(:,:,w)), ...
 'VariableNames',{'session','rat','pairs','ms','real','matched','shuffle','matched_delta','shuffle_delta','shuffle_p'})];
end
writetable(S,fullfile(out,'sessions.csv'))
F=readtable(fullfile(out,'inputs.csv'),'TextType','string');
assert(isequal(session,F.session))
for n=[29 26 18 11]
 use=true(29,1);
 if n==26, use=F.qc_pass==1; elseif n==18, use(19:end)=false; elseif n==11, use(1:18)=false; end
 assert(nnz(use)==n)
 for method=["matched","shuffle"]
  rows=table();
  for w=1:3
   a=S(S.ms==ms(w)&ismember(S.session,session(use)),:);
   v=a.(method+"_delta"); v(abs(v)<1e-12)=0;
   p=rank29(v);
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
