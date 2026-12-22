function test_core_matching()
% Independent dense-DP oracle and 1-D maximum-cardinality oracle.
rng(1234,'twister');for z=1:400
 h=events(randi([0 14]));b=events(randi([0 14]));for t=[.015 .025 .035]
  q=match_overlap(h,b,t);d=zeros(size(h,1)+1,size(b,1)+1);for i=1:size(h,1),for j=1:size(b,1),ov=min(h(i,2),b(j,2))-max(h(i,1),b(j,1));v=0;if ov>t+1e-12,v=d(i,j)+ov;end;d(i+1,j+1)=max([d(i,j+1),d(i+1,j),v]);end,end;assert(abs(sum(q(:,3))-d(end,end))<1e-9)
 end
end
[p,m]=match_peaks([0;.09],[.045;.14],.051);assert(size(p,1)<=m&&m==2);[p,m]=match_peaks([],[],.05);assert(isempty(p)&&m==0);fprintf('PASS: 1200 dense-DP comparisons and peak matching boundaries\n');
end
function e=events(n)
e=zeros(n,2);t=0;for i=1:n,t=t+rand*.1;e(i,:)=[t t+.02+rand*.11];t=e(i,2);end
end
