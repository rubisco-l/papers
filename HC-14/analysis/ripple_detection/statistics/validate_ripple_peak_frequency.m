function validate_ripple_peak_frequency()
fs=1250;t=(-156:156)'/fs;for f=[80 150 250],y=sin(2*pi*f*t);[v,~]=ripple_peak_frequency(y,fs);assert(abs(v-f)<2);end;fprintf('PASS: common raw-LFP frequency estimator at 80, 150 and 250 Hz.\n');
end
