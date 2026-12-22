function cfg = ripple_config()
% Central configuration for hc-14 paths and optional noise mode.
here=fileparts(mfilename('fullpath'));root=fileparts(fileparts(here));cfg=struct('project_root',root,'analysis_root',fullfile(root,'analysis'),'result_root',fullfile(root,'result'),'data_root',getenv('HC14_DATA_ROOT'),'info_root',getenv('HC14_INFO_ROOT'),'buzcode_root',getenv('HC14_BUZCODE_ROOT'),'selector_root',getenv('HC14_SELECTOR_ROOT'),'noise_mode',getenv('HC14_NOISE_MODE'),'candidate_file',fullfile(here,'control_candidates.csv'));
if isempty(cfg.noise_mode),cfg.noise_mode='candidate';end
% Rat11 hippocampal groups; first channel in each XML group is a proxy,
% independently checked against the recording's Hippo Left display tab.
cfg.rat11_hpc_shanks=17:20;
assert(ismember(cfg.noise_mode,{'off','candidate'}),'HC14_NOISE_MODE must be off or candidate');
for f={'data_root','info_root','buzcode_root','selector_root'},assert(~isempty(cfg.(f{1}))&&isfolder(cfg.(f{1})),'Set valid %s',f{1});end
end
