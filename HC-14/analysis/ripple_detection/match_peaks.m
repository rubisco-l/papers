function [pairs,maxCount]=match_peaks(author,detected,tolerance)
% One-to-one ascending peak distance, exact maximum cardinality audit.
% Inputs sorted seconds, tolerance seconds. pairs are 1-based index pairs.
author=author(:);detected=detected(:);assert(issorted(author)&&issorted(detected)&&isscalar(tolerance)&&tolerance>=0);edges=zeros(0,3);lo=1;hi=0;
for i=1:numel(author)
 while lo<=numel(detected)&&detected(lo)<author(i)-tolerance,lo=lo+1;end
 hi=max(hi,lo-1);while hi<numel(detected)&&detected(hi+1)<=author(i)+tolerance,hi=hi+1;end
 if hi>=lo,j=(lo:hi)';edges=[edges;[abs(detected(j)-author(i)) repmat(i,numel(j),1) j]];end %#ok<AGROW>
end
edges=sortrows(edges,[1 2 3]);usedA=false(numel(author),1);usedD=false(numel(detected),1);pairs=zeros(0,2);for k=1:size(edges,1),i=edges(k,2);j=edges(k,3);if ~usedA(i)&&~usedD(j),pairs(end+1,:)=[i j];usedA(i)=true;usedD(j)=true;end,end
% Sorted interval matching maximizes cardinality for 1D distance threshold.
i=1;j=1;maxCount=0;while i<=numel(author)&&j<=numel(detected),if detected(j)<author(i)-tolerance,j=j+1;elseif author(i)<detected(j)-tolerance,i=i+1;else,maxCount=maxCount+1;i=i+1;j=j+1;end,end
end
