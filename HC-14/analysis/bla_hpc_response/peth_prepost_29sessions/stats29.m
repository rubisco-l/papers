function stats29
% Compare paired session differences. Correct the two primary contrasts separately.

out='result/bla_hpc_response/peth_prepost_29sessions';
T=readtable(fullfile(out,'task.csv'),'TextType','string');
D=load(fullfile(out,'draws.mat')); Y=D.Y; N=D.N;
labels=["pyramidal","interneuron"]; controls=["matched","A","B"];
C=table(); R=table(); S=table();
cohorts=["primary","primaryQC","all","QC"];
w=[T.pre_pairs T.post_pairs]; w=w./sum(w,2);
pooled=sum(Y.*reshape(w,29,1,1,2),4);
poolN=sum(N.*reshape(w,29,1,1,2),4);
overall=table();
for cohort=cohorts
 use=true(29,1);
 if startsWith(cohort,"primary"), use=min(T.pre_pairs,T.post_pairs)>=20; end
 if endsWith(cohort,"QC"), use=use & T.qc==1; end
 n=nnz(use);
 rows=table();
 for u=1:2
  for j=1:3
   x=squeeze(mean(Y(:, :,1,:,u)-Y(:,:,j+1,:,u),2));
   x=[x x(:,2)-x(:,1)]; x(abs(x)<1e-12)=0;
   if cohort=="all"
    S=[S;table(T.session,T.rat,repmat(labels(u),29,1),repmat(controls(j),29,1),x(:,1),x(:,2),x(:,3), ...
     'VariableNames',{'session','rat','cell_type','control','pre','post','change'})];
   end
   effect=reshape(mean(pooled(:, :,1,1,u)-pooled(:,:,j+1,1,u),2),[],1);
   og=NaN;
   if j>1
    obs=mean(pooled(use,:,1,1,u),'all'); z=mean(poolN(use,:,j-1,1,u),1);
    og=min(1,2*(1+min(nnz(z<=obs+1e-12),nnz(z>=obs-1e-12)))/10001);
   end
   overall=[overall;table(cohort,n,labels(u),controls(j),median(effect(use)),rank29(effect(use)),og,...
    'VariableNames',{'cohort','n','cell_type','control','median','p','shift_p'})];
   v=x(use,:); g=NaN;
   if j>1
    observed=mean(Y(use,:,1,2,u)-Y(use,:,1,1,u),'all');
    null=mean(N(use,:,j-1,2,u)-N(use,:,j-1,1,u),1);
    g=min(1,2*(1+min(nnz(null<=observed+1e-12),nnz(null>=observed-1e-12)))/10001);
   end
   rows=[rows;table(n,labels(u),controls(j),median(v(:,1)),median(v(:,2)),median(v(:,3)),nnz(v(:,3)<0),nnz(v(:,3)>0), ...
    rank29(v(:,1)),rank29(v(:,2)),rank29(v(:,3)),g,'VariableNames', ...
    {'n','cell_type','control','pre','post','change','down','up','pre_p','post_p','paired_p','shift_p'})];
   for r=unique(T.rat)'
    a=x(use&T.rat==r,:);
    R=[R;table(cohort,n,labels(u),controls(j),r,size(a,1),mean(a(:,1)),mean(a(:,2)),mean(a(:,3)), ...
     'VariableNames',{'cohort','n','cell_type','control','rat','sessions','pre','post','change'})];
   end
  end
 end
 rows.cohort=repmat(cohort,6,1); rows.holm_A=nan(6,1); q=rows.control=="A";
 rows.holm_A(q)=holm(rows.paired_p(q)); rows.holm_all6=holm(rows.paired_p);
 C=[C;rows];
end
writetable(overall,fullfile(out,'overall.csv'))
writetable(C,fullfile(out,'comparison.csv'))
writetable(R,fullfile(out,'rats.csv'))
writetable(S,fullfile(out,'sessions.csv'))
end
function h=holm(p)
[x,i]=sort(p); h=p; h(i)=min(1,cummax(x.*(numel(x):-1:1)'));
end
