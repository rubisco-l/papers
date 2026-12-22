function cfg=batch_config()
cfg.dataRoot=getenv('HC14_DATA_ROOT');cfg.infoRoot=getenv('HC14_INFO_ROOT');cfg.buzcodeRoot=getenv('HC14_BUZCODE_ROOT');
assert(~isempty(cfg.dataRoot)&&~isempty(cfg.infoRoot)&&~isempty(cfg.buzcodeRoot),'Set HC14_DATA_ROOT, HC14_INFO_ROOT and HC14_BUZCODE_ROOT');
cfg.rats=[8 10];cfg.runWakeReviewThreshold=.8;cfg.buzcodeRevision='e615663b2b100782d1f378580f6d7aaa35c12937';
% Channel indices are zero-based; shank identifiers follow ShankChannels.mat.
cfg.profiles.rat08=struct('accelerometerChannels',[160 161 162],'hippocampalShanks',1:4);
cfg.profiles.rat10=struct('accelerometerChannels',[166 167 168],'hippocampalShanks',17:20);
% Rat11: tentative motion input selected by run/sleep signal comparison;
% no author ShankChannels.mat available; first XML contact is a proxy.
cfg.profiles.rat11=struct('accelerometerChannels',[160 161 162],'hippocampalShanks',17:20);
cfg.sleepSessions={'Rat11-20150321','Rat11-20150323','Rat11-20150325'};
envSessions=getenv('HC14_SLEEP_SESSIONS');if ~isempty(envSessions),cfg.sleepSessions=cellstr(strtrim(split(string(envSessions),',')))';end
end
