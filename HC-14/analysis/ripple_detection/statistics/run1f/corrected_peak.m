function hz=corrected_peak(f,z,c)
% Find the strongest qualifying local peak above fitted log-log background.
% f is a column of Hz and z is a nonnegative window power spectrum.
hz=NaN;
if ~all(isfinite(z)) || ~any(z>0), return; end
m=2*round(c.smoothHz/(2*mean(diff(f))))+1;
y=log10(max(movmean(z,m),realmin));
X=[ones(size(f)),log10(f)];
keep=true(size(f));
for j=1:3
    coef=X(keep,:)\y(keep);
    residual=y-X*coef;
    center=median(residual);
    scale=1.4826*median(abs(residual-center));
    if scale<1e-10, break; end
    keep=abs(residual-center)<2.5*scale;
end
% Check true local maxima on the full spectrum before restricting the search.
ix=find(residual(2:end-1)>residual(1:end-2)&residual(2:end-1)>=residual(3:end))+1;
ix=ix(f(ix)>=c.search(1)&f(ix)<=c.search(2)&residual(ix)>=c.minPeak);
[~,idx]=sort(residual(ix),'descend');
for k=ix(idx)'
    level=residual(k)-c.minProm;
    left=find(residual(1:k)>residual(k),1,'last');
    right=find(residual(k:end)>residual(k),1);
    if isempty(left), left=1; end
    if isempty(right), right=numel(f); else, right=k+right-1; end
    if min(residual(left:k))<=level && min(residual(k:right))<=level
        hz=f(k); return
    end
end
end
