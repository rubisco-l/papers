function summarize_cox_all()
% Summarize both nulls on fixed bands, preserving session and animal identity.
cfg = config();
control = cox_shift_config();
out = cfg.output;
assert(isfile(fullfile(out,'screening.csv')));
screen = readtable(fullfile(out,'screening.csv'),'TextType','string','Delimiter',',');
cohort = screen(logical(screen.included),:);
settings = struct('spw_hz',[2 8],'ripple_hz',[100 200],'center_ms',100,'alpha',.05);
freq = cfg.freq;
low = freq>=settings.spw_hz(1) & freq<=settings.spw_hz(2);
high = freq>=settings.ripple_hz(1) & freq<=settings.ripple_hz(2)+1e-8;
dirs = ["HPC_to_BLA","BLA_to_HPC"];
rows = table();
maps = struct();
for model = ["random","shift"]
    batch = cfg;
    if model=="shift", batch = control; end
    for r=1:2
        for j=1:height(cohort)
            name = cohort.session(j);
            direction = dirs(r);
            file = name+"_"+direction+".mat";
            a = cell(1,numel(batch.methods));
            for k=1:numel(a)
                a{k} = load(fullfile(batch.output,batch.methods(k),file),'row','d');
                assert(isfinite(a{k}.row.peak_stat),'Missing result %s',file);
            end
            x = struct('session',name,'rat',cohort.rat(j),'direction',direction, ...
                'model',model,'flagged',cohort.sleep_qc_flag(j),'events',a{1}.row.events, ...
                'clean_min',a{1}.row.clean_min);
            erp = a{1}.d;
            spec = a{2}.d;
            x.erp_point = a{1}.row.threshold_points>0;
            x.erp_max_p = max_rank(erp.traces,true);
            x.erp_peak_abs_z = max(abs(erp.z));
            x.erp_max = x.erp_max_p<settings.alpha;
            x.spectrum_point = a{2}.row.threshold_points>0;
            n = round(cfg.spec_window_s*cfg.analysis_fs);
            [psd,f] = pwelch(erp.traces',hamming(n),round(cfg.spec_overlap*n), ...
                cfg.spec_nfft,cfg.analysis_fs);
            psd = psd(f>0 & f<=cfg.freq(end),:)';
            assert(max(abs(psd(1,:)-spec.real))<1e-8);
            x.spectrum_max_p = max_rank(psd,false);
            x.spectrum_max = x.spectrum_max_p<settings.alpha;
            x.spectrum_peak_z = max(spec.z);
            band = spec.axis>=settings.spw_hz(1) & spec.axis<=settings.spw_hz(2);
            x.spw_spectrum_z = max(spec.z(band));
            x.spw_spectrum = x.spw_spectrum_z>=3;
            time = a{3}.d.axis;
            center = abs(time)<=settings.center_ms/1000;
            for k=3:4
                d = a{k}.d;
                prefix = ["power","itpc"];
                key = prefix(k-2);
                mask = false(size(d.z));
                keep = d.clusters.level==cfg.tf_reference_z & d.clusters.sign>0;
                if any(keep), mask(vertcat(d.clusters.indices{keep})) = true; end
                x.(key) = a{k}.row.reference_clusters>0;
                x.(key+"_peak_abs_z") = max(abs(d.z),[],'all');
                x.(key+"_spw") = any(mask(low,center),'all');
                x.(key+"_ripple") = any(mask(high,center),'all');
                x.(key+"_spw_delta") = mean(d.real(low,center)-d.null_mean(low,center),'all');
                x.(key+"_ripple_delta") = mean(d.real(high,center)-d.null_mean(high,center),'all');
            end
            x.pac = NaN;
            x.pac_roi = NaN;
            x.pac_roi_z = NaN;
            x.blocks = NaN;
            if model=="random"
                d = a{5}.d;
                sig = ismember(d.labels,find(d.p<cfg.pac_alpha));
                x.pac = double(any(sig,'all'));
                x.pac_roi = double(any(sig(high,low),'all'));
                x.pac_roi_z = mean(d.mean_z(high,low),'all');
                x.blocks = d.blocks;
                maps.pac(j,:,:,r) = d.mean_z;
            else
                assert(a{1}.row.surrogates==control.n_event_surrogates);
                maps.erp(j,:,r) = erp.real-erp.null_mean;
                maps.spec(j,:,r) = spec.z;
                maps.power(j,:,:,r) = a{3}.d.z;
                maps.itpc(j,:,:,r) = a{4}.d.z;
                maps.erp_t = erp.axis;
                maps.spec_f = spec.axis;
            end
            rows = [rows;struct2table(x)];
        end
    end
end
maps.shift_draws = control.n_event_surrogates;
maps.freq = freq;
maps.tf_t = time;
maps.rat = char(cohort.rat);
maps.directions = cellstr(dirs);
save(fullfile(out,'figure_data.mat'),'maps','settings','-v7');
writetable(sortrows(rows,{'session','direction','model'}),fullfile(out,'metrics.csv'));
keys = ["erp_point","erp_max","spectrum_point","spectrum_max","spw_spectrum", ...
    "power","power_spw","power_ripple","itpc","itpc_spw","itpc_ripple","pac","pac_roi"];
values = ["erp_peak_abs_z","spectrum_peak_z","spw_spectrum_z","power_peak_abs_z", ...
    "itpc_peak_abs_z","power_spw_delta","power_ripple_delta","itpc_spw_delta", ...
    "itpc_ripple_delta","pac_roi_z"];
counts = table();
effects = table();
for model=["random","shift"]
    for direction=dirs
        for group=["all","qc_pass",unique(rows.rat)']
            use = rows.model==model & rows.direction==direction;
            if group=="qc_pass", use = use & ~rows.flagged; end
            if startsWith(group,"Rat"), use = use & rows.rat==group; end
            for measure=keys
                y = rows.(measure)(use);
                if all(isnan(y)), continue; end
                hits = nnz(y==1);
                total = nnz(isfinite(y));
                counts = [counts;table(model,direction,group,measure,hits,total)];
            end
            for measure=values
                y = rows.(measure)(use);
                if all(isnan(y)), continue; end
                q = prctile(y,[25 50 75]);
                effects = [effects;table(model,direction,group,measure,q(1),q(2),q(3), ...
                    'VariableNames',{'model','direction','group','measure','q25','median','q75'})];
            end
        end
    end
end
writetable(counts,fullfile(out,'counts.csv'));
writetable(effects,fullfile(out,'effects.csv'));
summarize_bla_hpc(cfg,rows);
disp(counts(counts.group=="all",:));
fprintf('PASS %d sessions, %d animals, %d directional null summaries.\n', ...
    height(cohort),numel(unique(cohort.rat)),height(rows));
end

function p = max_rank(a,twoSided)
% Rank one maximum per trace with the same pooled centering/scaling for all rows.
z = (a-mean(a,1))./std(a,0,1);
if twoSided, z = abs(z); end
peak = max(z,[],2);
assert(all(isfinite(peak)));
p = nnz(peak>=peak(1))/numel(peak);
end
