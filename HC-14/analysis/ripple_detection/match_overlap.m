function pairs=match_overlap(h,b,threshold)
% Ordered one-to-one matching maximizing summed overlap. Inputs N x 2 sorted
% start/stop, nondecreasing stop. Pair iff overlap > threshold + 1e-12.
% Output [HPC_index BLA_index overlap_seconds], one-based indices.
assert(size(h,2)==2&&size(b,2)==2&&issorted(h(:,1))&&issorted(h(:,2))&&issorted(b(:,1))&&issorted(b(:,2)));n=size(b,1);treeScore=zeros(n+1,1);treeNode=zeros(n+1,1);nodeI=zeros(0,1);nodeJ=zeros(0,1);nodeV=zeros(0,1);nodePrev=zeros(0,1);lo=1;
for i=1:size(h,1)
 while lo<=n && b(lo,2)<=h(i,1)+threshold,lo=lo+1;end
 j=lo;pending=zeros(0,3);
 while j<=n && b(j,1)<h(i,2)-threshold
  ov=min(h(i,2),b(j,2))-max(h(i,1),b(j,1));if ov>threshold+1e-12
   k=j-1;best=0;prev=0;while k>0,if treeScore(k+1)>best,best=treeScore(k+1);prev=treeNode(k+1);end;k=bitand(k,k-1);end
   nodeI(end+1)=i;nodeJ(end+1)=j;nodeV(end+1)=ov;nodePrev(end+1)=prev;pending(end+1,:)=[j best+ov numel(nodeI)];
  end;j=j+1;
 end
 for z=1:size(pending,1),k=pending(z,1);while k<=n,if pending(z,2)>treeScore(k+1),treeScore(k+1)=pending(z,2);treeNode(k+1)=pending(z,3);end;low=k-bitand(k,k-1);k=k+low;end,end
end
k=n;best=0;node=0;while k>0,if treeScore(k+1)>best,best=treeScore(k+1);node=treeNode(k+1);end;k=bitand(k,k-1);end
pairs=zeros(0,3);while node~=0,pairs(end+1,:)=[nodeI(node) nodeJ(node) nodeV(node)];node=nodePrev(node);end;pairs=flipud(pairs);
end
