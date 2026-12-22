function validate_fma_adapter()
% Fixed synthetic data verifies adapter vs original on a contiguous baseline.
fs=1250;t=(0:fs*20-1)'/fs;rngState=rng;cleanup=onCleanup(@()rng(rngState));rng(20261203);x=randn(size(t));for center=[4 8 12 16],x=x+7*exp(-((t-center)/.035).^2).*sin(2*pi*150*t);end
bounds=[1 5];mask=t>=bounds(1)&t<=bounds(2);args={'thresholds',[1 4],'durations',[30 20 130],'frequency',fs,'show','off'};[a,sa]=FindRipples([t x],'baseline',bounds,args{:});[b,sb]=FindRipplesMaskedBaseline([t x],'baselinemask',mask,args{:});assert(~isempty(a)&&isequaln(a,b)&&isequaln(sa,sb),'FMAToolbox adapter equivalence failed');fprintf('PASS: FMA baseline mask adapter equals original for contiguous baseline (%d events).\n',size(a,1));
end
