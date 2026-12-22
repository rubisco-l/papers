function run_oneminute_compare()
% Same fixed channel and reference masks; only baseline interval changes.
cfg=ripple_config();a=getenv('HC14_BASELINE_PILOT_DIR');assert(~isempty(a)&&isfolder(a));T=readtable(fullfile(a,'candidates.csv'),'TextType','string');sessions=unique(T.session,'stable');info=struct();
for si=1:numel(sessions)
 s=char(sessions(si));src=fullfile(cfg.data_root,s(1:5),s,[s '.rip.evt']);f=fopen(src);line=fgetl(f);fclose(f);tokens=regexp(line,'Ripple\s+start\s+(\d+)','tokens','once');assert(~isempty(tokens));ch=str2double(tokens{1});ref=oneminute_reference(cfg,a,s);p=jsondecode(fileread(fullfile(ref,'detector_parameters.json')));subset=T(T.session==string(s)&T.selected_rank==1,:);assert(height(subset)==size(p.intervals,1));[~,o]=sort(subset.epoch);subset=subset(o,:);assert(isequal(subset.epoch',(1:size(p.intervals,1))));windows=[subset.start_s subset.end_s];
 for cond={'epoch','one_minute'}
  name=cond{1};out=fullfile(a,s,name);assert(~isfolder(out));setenv('HC14_OUTPUT_DIR',out);opts=struct('noise_channel0',[],'noise_structure','','forced_channel0',ch,'reference_run',ref);if startsWith(s,'Rat11-'),opts.candidate_channel0=p.candidate_channel0;end;if strcmp(name,'one_minute'),opts.baseline_windows=windows;end
  fprintf('\n=== %s ch %d %s ===\n',s,ch,name);ripple_detect_core(s,opts);
  q=struct('session',s,'condition',name,'channel0',ch,'channel_interpretation','event label as zero-based channel hypothesis; not confirmed','reference_run',ref,'baseline_selection_source',fullfile(a,'candidates.csv'),'baseline_windows',windows,'data_root',cfg.data_root,'info_root',cfg.info_root,'buzcode_root',cfg.buzcode_root,'selector_root',cfg.selector_root,'matlab_version',version);
  f=fopen(fullfile(out,'run_metadata.json'),'w');fwrite(f,jsonencode(q,PrettyPrint=true));fclose(f);
 end
end
end
