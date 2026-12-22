function paired_ranks
% Compare pre and post rank associations on identical units. Preserve paired Z scores.
rng(20261220,'twister')
root='result/bla_hpc_response/unit_danger';
U=readtable(fullfile(root,'02_zones','joined.csv'),'TextType','string','Delimiter',',');
R=table();
for type=["interneuron","pyramidal"]
 for outcome=["DSI","DSI2","puff_delta"]
  ok=U.type==type&isfinite(U.pre_z)&isfinite(U.post_z)&isfinite(U.(outcome));
  S=U(ok,:); X=[]; ids=strings(0,1);
  for s=unique(S.session)'
   a=S{S.session==s,{'pre_z','post_z',char(outcome)}};
   if size(a,1)<2||any(range(a)==0),continue;end
   b=tiedrank(a); X=[X;(b-mean(b,1))/height(b)];ids=[ids;repmat(s,height(b),1)];
  end
  X=X./vecnorm(X); d=X(:,2)-X(:,1); y=X(:,3); v=zeros(1,10000);
  for s=unique(ids)'
   a=d(ids==s); b=y(ids==s);
   [~,index]=sort(rand(numel(a),10000),1);
   v=v+a'*b(index);
  end
  p=(1+nnz(abs(v)>=abs(d'*y)-1e-12))/10001;
  R=[R;table(type,outcome,numel(y),numel(unique(ids)),X(:,1)'*y,X(:,2)'*y,d'*y,p,...
  'VariableNames',{'type','outcome','n','sessions','pre_r','post_r','delta_r','permutation_p'})];
 end
end
writetable(R,fullfile(root,'05_association','paired_ranks.csv'))
end
