function [w,t] = ppi_kernel(f,fs)
% Two-cycle Hann demodulator. Input Hz, output column weights and local seconds.
n = round(2*fs/f);
t = (0:n)'/fs;
h = .5-.5*cos(2*pi*(0:n)'/n);
w = exp(-4i*pi*(0:n)'/n).*h/sum(h);
assert(abs(sum(w))<1e-10);
end
