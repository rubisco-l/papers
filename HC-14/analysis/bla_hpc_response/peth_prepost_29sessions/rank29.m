function p=rank29(x)
% Convolve doubled midranks to obtain the exact sign-flip distribution.
x=x(abs(x)>1e-12); r=2*tiedrank(round(abs(x),12));
v=1;
for k=r(:)', v=conv(v,[.5 zeros(1,k-1) .5]); end
p=sum(v(abs(2*(0:numel(v)-1)-sum(r))>=abs(r'*sign(x))));
end
