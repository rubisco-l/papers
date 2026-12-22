function run_oneminute_sensitivity()
% Second/third independently preselected NREM windows with same channel/mask.
cfg=ripple_config();a=getenv('HC14_BASELINE_PILOT_DIR');T=readtable(fullfile(a,'candidates.csv'),'TextType','string');sessions=unique(T.session,'stable');
for si=1:numel(sessions)
 s=char(sessions(si));src=fullfile(cfg.data_root,s(1:5),s,[s '.rip.evt']);f=fopen(src);line=fgetl(f);fclose(f);token=regexp(line,'Ripple\s+start\s+(\d+)','tokens','once');ch=str2double(token{1});ref=oneminute_reference(cfg,a,s);p=jsondecode(fileread(fullfile(ref,'detector_parameters.json')));
 for rank=2:3
  subset=T(T.session==string(s)&T.selected_rank==rank,:);[~,o]=sort(subset.epoch);subset=subset(o,:);if height(subset)~=size(p.intervals,1),fprintf('SKIP %s rank %d missing eligible candidates\n',s,rank);continue,end
  windows=[subset.start_s subset.end_s];out=fullfile(a,s,sprintf('one_minute_rank%d',rank));assert(~isfolder(out));setenv('HC14_OUTPUT_DIR',out);opts=struct('noise_channel0',[],'noise_structure','','forced_channel0',ch,'reference_run',ref,'baseline_windows',windows);if startsWith(s,'Rat11-'),opts.candidate_channel0=p.candidate_channel0;end;fprintf('\n=== %s ch %d candidate rank %d ===\n',s,ch,rank);ripple_detect_core(s,opts);q=struct('session',s,'candidate_rank',rank,'channel0',ch,'reference_run',ref,'baseline_windows',windows,'channel_interpretation','event label as zero-based channel hypothesis only');f=fopen(fullfile(out,'run_metadata.json'),'w');fwrite(f,jsonencode(q,PrettyPrint=true));fclose(f);
 end
end
end
