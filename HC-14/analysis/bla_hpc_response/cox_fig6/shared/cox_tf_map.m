function [d,metric] = cox_tf_map(wave,c,plan,cfg,isITPC)
% Standardize real event-locked responses using the configured surrogate maps.
stride = c.fs/cfg.tf_fs;
radius = floor(cfg.half_s*cfg.tf_fs);
lags = -radius:radius;
d.axis = lags/cfg.tf_fs;
d.frequency_hz = cfg.freq;
d.z = nan(numel(cfg.freq),numel(lags));
d.real = d.z;
d.null_mean = d.z;
d.null_sd = d.z;
w = cox_weights(plan,c,stride);
for f=1:numel(cfg.freq)
    z = complex(wave.Data.z(:,1,f),wave.Data.z(:,2,f));
    if isITPC
        x = z./max(abs(z),realmin('single'));
        all = abs(cox_average(x,w,lags));
    else
        x = double(abs(z)).^2;
        x = (x-mean(x))./std(x);
        all = cox_average(x,w,lags);
    end
    n = all(2:end,:);
    d.real(f,:) = all(1,:);
    d.null_mean(f,:) = mean(n,1);
    d.null_sd(f,:) = std(n,0,1);
    d.z(f,:) = (d.real(f,:)-d.null_mean(f,:))./d.null_sd(f,:);
end
[d.contour_levels,d.clusters] = cox_tf_clusters(d.z,cfg);
ref = find(d.clusters.level==cfg.tf_reference_z);
[~,linear] = max(abs(d.z(:)));
[f,t] = ind2sub(size(d.z),linear);
metric = {d.real(linear)-d.null_mean(linear),d.z(linear),d.axis(t),NaN,cfg.freq(f), ...
    nnz(abs(d.z)>=cfg.tf_reference_z),numel(ref),NaN,"reference_Z5_cluster"};
end

function [levels,stats] = cox_tf_clusters(z,cfg)
% Keep at most five Cox cluster contours and always record the Z=5 reference.
stats = table();
validLevel = [];
noAllFreq = [];
extent = cfg.tf_cluster_extent;
for level=cfg.tf_z
    sizes = [];
    for sign=[1 -1]
        [groups,~] = cox_clusters(sign*z>=level,extent);
        for k=1:numel(groups)
            pix = groups{k};
            [f,t] = ind2sub(size(z),pix);
            sizes(end+1) = max(f)-min(f)+1;
            row = table(level,sign,min(f),max(f),min(t),max(t),numel(pix), ...
                max(sign*z(pix)),{pix},'VariableNames',{'level','sign','min_frequency_bin', ...
                'max_frequency_bin','min_time_bin','max_time_bin','n_pixels','peak_abs_z','indices'});
            stats = [stats;row];
        end
    end
    if ~isempty(sizes)
        validLevel(end+1) = level;
        if max(sizes)<size(z,1), noAllFreq(end+1) = level; end
    end
end
if isempty(stats)
    stats = table('Size',[0 9],'VariableTypes',{'double','double','double','double', ...
        'double','double','double','double','cell'},'VariableNames',{'level','sign', ...
        'min_frequency_bin','max_frequency_bin','min_time_bin','max_time_bin','n_pixels','peak_abs_z','indices'});
end
levels = [];
if ~isempty(noAllFreq)
    available = validLevel(validLevel>=noAllFreq(1));
    levels = available(unique(round(linspace(1,numel(available),min(5,numel(available))))));
end
end
