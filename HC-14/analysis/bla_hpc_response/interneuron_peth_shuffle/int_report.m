function int_report(out,T,Y,N)
% Comparison with previous matched effect and two independent null constructions.
v=squeeze(mean(Y,2)); X=v(:,1)-v(:,2:4);
assert(max(abs(X(:,1)-T.int_difference_hz_per_unit))<1e-8)
S=T; S.real_rate=v(:,1); S.matched_rate=v(:,2); S.A_rate=v(:,3); S.B_rate=v(:,4);
S.A_delta=X(:,2); S.B_delta=X(:,3);
S.A_p=tailprob(v(:,1),N(:,:,1)); S.B_p=tailprob(v(:,1),N(:,:,2));
writetable(S,fullfile(out,'sessions.csv'))
C=table(); R=table();
for n=[18 17]
 use=T.level~="Rat08-20130712"|n==18;
 labels=["matched","A","B"];
 for k=1:3
  d=X(use,k); d(abs(d)<1e-12)=0; g=NaN;
  if k>1, g=tailprob(mean(v(use,1)),mean(N(use,:,k-1),1)); end
  C=[C;table(n,labels(k),sum(d<0),sum(d==0),sum(d>0),median(d),int_rank(d),g,...
   'VariableNames',{'n','control','down','zero','up','median','wilcoxon','group_p'})];
  for r=unique(T.rat)'
   a=X(use&T.rat==r,k);
   R=[R;table(n,labels(k),r,numel(a),mean(a),'VariableNames',{'n','control','rat','sessions','mean'})];
  end
 end
end
writetable(C,fullfile(out,'comparison.csv')); writetable(R,fullfile(out,'rats.csv'))
disp(C)
end
function p=tailprob(x,Y)
p=min(1,2*(1+min(sum(Y<=x+1e-12,2),sum(Y>=x-1e-12,2)))/(size(Y,2)+1));
end
