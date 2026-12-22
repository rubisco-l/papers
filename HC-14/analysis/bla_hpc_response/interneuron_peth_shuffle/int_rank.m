function p=int_rank(x)
% Exact two-sided signed ranks with numerical ties.
x=x(abs(x)>1e-12); r=tiedrank(round(abs(x),12)); v=0;
for j=1:numel(r), v=[v;v+r(j)]; end
p=mean(abs(2*v-sum(r))>=abs(sum(r.*sign(x))));
end
