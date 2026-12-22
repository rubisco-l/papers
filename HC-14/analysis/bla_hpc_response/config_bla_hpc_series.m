function cfg = config_bla_hpc_series()
% Parameters and result names for the eight sequential HC-14 analyses.
cfg = config_bla_hpc_followup(true);
cfg.method_dirs = ["event_robustness","nrem_stability","task_prepost","swr_wait_time", ...
    "swr_waveform_recruitment","cross_region_phase","assembly_reactivation","replay"];
cfg.methods = ["robustness_analysis","nrem_stability_analysis","task_prepost_analysis", ...
    "swr_wait_analysis","swr_waveform_analysis","cross_phase_analysis", ...
    "assembly_analysis","replay_analysis"];
cfg.labels = ["对齐与孤立窗口稳健性","连续 NREM 片段稳定性","训练前后 NREM","下一条 SWR 等待时间", ...
    "海马波形与 SWR 招募","海马 spike 与 BLA 相位","海马 assembly 重激活","海马 replay 解码"];
cfg.primary = ["trough_50ms","pyramidal_bootstrap","post_minus_pre", ...
    "swr_risk_200ms","hpc_swr_active_fraction","between_event_ppc", ...
    "assembly_change","replay_fraction_change"];
cfg.iso_windows_s = [.025 .05 .10];
cfg.bootstrap_reps = 1000;
cfg.minimum_segments = 4;
cfg.minimum_phase_pairs = 20;
cfg.minimum_phase_spikes = 40;
cfg.phase_shuffles = 499;
cfg.minimum_task_pairs = 20;
cfg.wait_bins_s = [.05 .10 .2];
cfg.wave_window_s = .25;
cfg.minimum_template_units = 8;
cfg.behavior_bin_s = .10;
cfg.behavior_min_speed_cm_s = 8;
cfg.assembly_bin_s = .025;
cfg.replay_bin_s = .010;
cfg.replay_bin_cm = 5;
cfg.replay_shuffles = 199;
cfg.replay_max_behavior_error_cm = 30;
cfg.replay_min_active_units = 4;
cfg.replay_min_bins = 4;
end
