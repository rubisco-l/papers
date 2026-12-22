function export_cox_clusters(cfg)
% Export the qualified cluster extents with physical axes beside the MATLAB maps.
if nargin==0, cfg = config(); end
for method=3:numel(cfg.methods)
    folder = fullfile(cfg.output,cfg.methods(method));
    sessions = readtable(fullfile(folder,'by_session.csv'),'TextType','string');
    rows = table('Size',[0 16],'VariableTypes',{'string','string','string', ...
        'double','double','double','double','double','double','double','double', ...
        'double','double','double','double','double'},'VariableNames', ...
        {'session','rat','direction','threshold_z','cluster_sign','start_ms','end_ms', ...
        'phase_low_hz','phase_high_hz','response_low_hz','response_high_hz', ...
        'n_pixels','peak_stat','peak_time_ms','peak_frequency_hz','cluster_p'});
    for k=1:height(sessions)
        s = sessions(k,:);
        if ~isfinite(s.peak_stat), continue; end
        file = fullfile(folder,s.session+"_"+s.direction+".mat");
        saved = load(file,'d');
        d = saved.d;
        f = d.frequency_hz;
        if method<5
            % Include the published contour levels and the fixed Z=5 reference.
            z = d.clusters(ismember(d.clusters.level,[d.contour_levels cfg.tf_reference_z]),:);
            for j=1:height(z)
                t = z(j,:);
                idx = t.indices{1};
                [peak,q] = max(t.sign*d.z(idx));
                [resp,ti] = ind2sub(size(d.z),idx(q));
                value = {t.level,t.sign,1000*d.axis(t.min_time_bin),1000*d.axis(t.max_time_bin), ...
                    NaN,NaN,f(t.min_frequency_bin),f(t.max_frequency_bin),t.n_pixels, ...
                    t.sign*peak,1000*d.axis(ti),f(resp),NaN};
                rows = append_cluster(rows,s,value);
            end
        else
            for j=1:numel(d.p)
                pix = find(d.labels==j);
                [f2,f1] = ind2sub(size(d.t),pix);
                [stat,q] = max(d.t(pix));
                value = {NaN,1,NaN,NaN,f(min(f1)),f(max(f1)),f(min(f2)),f(max(f2)), ...
                    numel(pix),stat,NaN,f(f2(q)),d.p(j)};
                rows = append_cluster(rows,s,value);
            end
        end
    end
    writetable(rows,fullfile(folder,'clusters.csv'));
end
end

function rows = append_cluster(rows,s,values)
% Retain session identity and a consistent set of cluster properties.
values = [{s.session,s.rat,s.direction},values];
row = cell2table(values,'VariableNames',rows.Properties.VariableNames);
rows = [rows;row];
end
