function wave = cox_wavelets(cache,session,c,region,cfg)
% Return a memory-mapped 250 Hz complex Morlet series for each clean trial.
stride = c.fs/cfg.tf_fs;
counts = ceil(c.count/stride);
n = sum(counts);
file = fullfile(cache,session+"_morlet_"+cfg.regions(region)+".bin");
if ~isfile(file)
    fprintf('  %s %s computing complex Morlets\n',session,cfg.regions(region));
    % Reflect each clean trial by 5 s and concatenate padded trials for FFT filtering.
    % The truncated kernel reaches no farther than the padding at any retained point.
    pad = round(cfg.pad_s*c.fs);
    starts = [1;1+cumsum(c.count(1:end-1)+2*pad)];
    x = zeros(sum(c.count+2*pad),1,'single');
    ix = zeros(n,1);
    first = 1;
    for j=1:numel(c.count)
        len = c.count(j);
        relative = (0:len-1)';
        joined = starts(j)+(0:len+2*pad-1)';
        reflected = mod((-pad:len+pad-1)',2*(len-1));
        reflected = min(reflected,2*(len-1)-reflected);
        x(joined) = c.lfp(c.pos(j)+reflected,region);
        ix(first:first+counts(j)-1) = starts(j)+pad+relative(1:stride:end);
        first = first+counts(j);
    end
    half = (-pad:pad)'/c.fs;
    partial = file+".partial";
    fid = fopen(partial,'w','ieee-le');
    assert(fid>=0);
    finish = onCleanup(@() fclose(fid));
    nfft = 65536;
    % Reuse the input FFTs across the 50 filters using overlap-save convolution.
    overlap = numel(half)-1;
    hop = nfft-overlap;
    blocks = ceil((numel(x)+pad)/hop);
    input = [zeros(overlap,1,'single');x;zeros(blocks*hop-numel(x),1,'single')];
    xfft = fft(input((1:nfft)'+(0:blocks-1)*hop),[],1);
    clear input x
    yidx = ix+pad-1;
    pick = 1+overlap+mod(yidx,hop)+nfft*floor(yidx/hop);
    for k=1:numel(cfg.freq)
        w = exp(2i*pi*half*cfg.freq(k)).*exp(-4*log(2)*half.^2/cfg.fwhm(k)^2);
        w = single(w/sum(abs(w)));
        result = ifft(xfft.*fft(w,nfft),[],1);
        z = result(pick);
        assert(fwrite(fid,[real(z);imag(z)],'single')==2*n);
    end
    clear finish
    movefile(partial,file);
end
info = dir(file);
assert(info.bytes==4*2*n*numel(cfg.freq),'Incomplete wavelet cache for %s',session);
wave = memmapfile(file,'Format',{'single',[n 2 numel(cfg.freq)],'z'});
end
