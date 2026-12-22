function [v,raw,ess,imb] = ppi_measure(pre,post,ix)
% Standardize each rotated phase-difference vector to observed pre-phase bin shares.
% Inputs are complex analytic samples and index columns (real first). Return PPI,
% unweighted PPI, fractional effective size and first-harmonic imbalance.
n = size(ix,1);
k = 2+2*(n>=100)+4*(n>=300);
bin = uint8(1+floor(mod(angle(pre),2*pi)*(k/(2*pi))));
pre = pre./abs(pre);
z = conj(pre).*(post./abs(post));
target = accumarray(double(bin(ix(:,1))),1,[k 1])/n;
for a=1:256:size(ix,2)
    cols = a:min(a+255,size(ix,2));
    x = ix(:,cols);
    id = double(bin(x)) + (0:numel(cols)-1)*k;
    count = accumarray(id(:),1,[k*numel(cols) 1]);
    % Reject the comparison if any pre-phase bin is empty.
    if any(count==0)
        error('Missing phase stratum: n=%d, k=%d',n,k);
    end
    weight = repmat(target,numel(cols),1)./count;
    wt = reshape(weight(id),size(x));
    y = z(x);
    raw(cols) = abs(mean(y,1));
    v(cols) = abs(sum(wt.*y,1));
    ess(cols) = 1./(n*sum(wt.^2,1));
    imb(cols) = abs(sum(wt.*pre(x),1)-mean(pre(ix(:,1))));
end
assert(all(isfinite(v)) && abs(raw(1)-v(1))<1e-6);
end
