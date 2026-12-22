function cfg=config_gain
% Run from project root after sourcing analysis/hc14_paths.env.
cfg.data=getenv('HC14_DATA_ROOT');
cfg.archive=getenv('HC14_ARCHIVE');
cfg.src='result/bla_hpc_response/peth_prepost_29sessions';
cfg.out='result/bla_hpc_response/peth_prepost_gain';
cfg.detection='result/ripple_detection';
cfg.index=fullfile(cfg.detection,'combined_32_20261218_01/buzcode/epoch_nrem_summary.csv');
cfg.manifests=["result/bla_hpc_response/session18_20261214_01/sessions18.csv", ...
 "analysis/ripple_detection/session_manifest_20261218.csv"];
cfg.sessions=strings(0,1); % Empty means all. Subsets use preceding checkpoint RNG.
cfg.buffer=.1;
cfg.sigmaBins=2;
cfg.windows=[50 100 250];
cfg.floors=[0 .1 .5];
cfg.minPairs=20;
% Fixed by original 29-session checkpoints and the cross-checks.
cfg.seed=20261216;
cfg.draws=10000;
cfg.bin=.01;
end
