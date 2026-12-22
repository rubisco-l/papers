function cfg=matlab_analysis_config()
% Central configuration for current MATLAB-native analysis workflows.
here=fileparts(mfilename('fullpath'));cfg.root=fileparts(fileparts(here));cfg.data_root=getenv('HC14_DATA_ROOT');cfg.info_root=getenv('HC14_INFO_ROOT');cfg.buzcode_root=getenv('HC14_BUZCODE_ROOT');cfg.selector_root=getenv('HC14_SELECTOR_ROOT');cfg.fma_root=getenv('HC14_FMAT_ROOT');cfg.output=getenv('HC14_OUTPUT_DIR');
cfg.sessions={'Rat11-20150321','Rat11-20150323','Rat11-20150325'};
cfg.baseline_candidate_run=getenv('HC14_BASELINE_SOURCE');if isempty(cfg.baseline_candidate_run),cfg.baseline_candidate_run=fullfile(cfg.root,'result','matlab_core_migration_20261125_04');end
cfg.qc_session=getenv('HC14_QC_SESSION');if isempty(cfg.qc_session),cfg.qc_session='Rat11-20150321';end;cfg.qc_comparison_run=getenv('HC14_QC_COMPARISON');if isempty(cfg.qc_comparison_run),cfg.qc_comparison_run=fullfile(cfg.root,'result','ripple_detection','rat11_baseline_rules_20261125_02');end;cfg.qc_seed=20261125;cfg.qc_sample_per_stratum=80;
cfg.qc_baseline_epoch=2;cfg.qc_baseline_quantiles=[0 .25 .5 .75 1];
cfg.states_root=fullfile(cfg.root,'result','sleep_states_20261125_114614','sessions');cfg.reference_manifest=fullfile(here,'oneminute_rat11_references.csv');cfg.max_candidates=20;cfg.selection_seconds=60;cfg.step_seconds=10;cfg.max_selected=3;cfg.fs=1250;cfg.band=[100 200];cfg.jump_adc=1000;cfg.rng_seed=20261120;cfg.n_shifts=999;cfg.min_shift_s=30;cfg.overlap_ms=[15 25 35];cfg.peak_windows_ms=[50 100 150];cfg.baselines={'epoch','sleep'};
n=getenv('HC14_SHIFT_ITERS');if ~isempty(n),cfg.n_shifts=str2double(n);assert(isfinite(cfg.n_shifts)&&cfg.n_shifts>=1&&mod(cfg.n_shifts,1)==0);end
filter=getenv('HC14_SESSION_FILTER');
cfg.unified_run=fullfile(cfg.root,'result','unified_ripples_20261119_01');cfg.overlap_states_root=fullfile(cfg.root,'result','fig2c_resumed_20261118_101058','sessions');cfg.overlap_sessions={'Rat08-20130708','Rat08-20130709','Rat08-20130710','Rat10-20140619','Rat10-20140620','Rat10-20140622'};if ~isempty(filter)&&ismember(filter,cfg.overlap_sessions),cfg.overlap_sessions={filter};end
% Overlap workflows use the same session manifest as the detector, including
% per-session state files. Keep historical batch settings above for other tasks.
cfg.overlap_manifest=getenv('HC14_SESSION_MANIFEST');if isempty(cfg.overlap_manifest),cfg.overlap_manifest=fullfile(here,'session_manifest.csv');end
m=readtable(cfg.overlap_manifest,'TextType','string','Delimiter',',');assert(all(ismember({'session','states_file'},m.Properties.VariableNames))&&height(m)>0&&numel(unique(m.session))==height(m));
requested=getenv('HC14_SESSIONS');if ~isempty(requested),names=strtrim(split(string(requested),','));assert(all(ismember(names,m.session))&&numel(unique(names))==numel(names));[~,ix]=ismember(names,m.session);m=m(ix,:);elseif ~isempty(filter),assert(ismember(string(filter),m.session));m=m(m.session==string(filter),:);end
cfg.coripple_sessions=cellstr(m.session(:))';cfg.overlap_state_files=cell(1,height(m));for i=1:height(m),p=char(m.states_file(i));if ~startsWith(p,filesep),p=fullfile(cfg.root,p);end;cfg.overlap_state_files{i}=p;end
cfg.coripple_run=getenv('HC14_OVERLAP_RUN');if isempty(cfg.coripple_run),cfg.coripple_run=fullfile(cfg.root,'result','ripple_detection','unified_nine_sessions_20261130_01');end
cfg.overlap_baselines={'epoch'};
if strcmp(getenv('HC14_BATCH_GROUP'),'rat08_rat10'),cfg.sessions=cfg.overlap_sessions;cfg.states_root=cfg.overlap_states_root;cfg.reference_manifest=fullfile(here,'oneminute_rat08_rat10_references.csv');end
end
