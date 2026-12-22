function y=smooth(x,span,varargin)
% Limited compatibility for Buzcode moving-average smooth calls.
assert(isvector(x)&&isscalar(span)&&isfinite(span)&&span>=1,'Unsupported smooth input');
if ~isempty(varargin), assert(strcmpi(varargin{1},'moving'),'Unsupported smooth method'); end
span=max(1,round(span)); if mod(span,2)==0,span=span-1;end
% MATLAB smooth moving uses progressively shorter odd spans at endpoints.
n=numel(x); wasrow=isrow(x); x=x(:); y=movmean(x,span,'omitnan'); h=floor(span/2);
for i=1:min(h,floor((n-1)/2))
 y(i)=mean(x(1:2*i-1),'omitnan'); y(n-i+1)=mean(x(n-2*i+2:n),'omitnan');
end
if wasrow,y=y';end
end
