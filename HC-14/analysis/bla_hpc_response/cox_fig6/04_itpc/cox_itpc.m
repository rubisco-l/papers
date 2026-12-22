function [d,metric] = cox_itpc(wave,c,plan,cfg)
% Compare cross-trial phase concentration to Cox's surrogate-event distribution.
[d,metric] = cox_tf_map(wave,c,plan,cfg,true);
end
