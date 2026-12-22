function out=merge_intervals_matlab(x)
% Merge sorted overlapping/touching half-open intervals.
if isempty(x),out=zeros(0,2);return,end
x=sortrows(x,[1 2]);assert(all(x(:,2)>=x(:,1)));out=x(1,:);for i=2:size(x,1),if x(i,1)<=out(end,2),out(end,2)=max(out(end,2),x(i,2));else,out(end+1,:)=x(i,:);end,end
end
