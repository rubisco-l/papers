function [d,metric] = cox_wavelet_power(wave,c,plan,cfg)
% Compare real and surrogate mean NREM-normalized Morlet power maps.
[d,metric] = cox_tf_map(wave,c,plan,cfg,false);
end
