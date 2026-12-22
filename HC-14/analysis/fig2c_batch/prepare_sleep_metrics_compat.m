function outputDir=prepare_sleep_metrics_compat(buzcodeRoot,outputDir)
% Build a narrowly patched upstream metrics function in a new run directory.
% Inputs: Buzcode root and new output directory. Output: generated path.
% Patch pairs time-bin vectors as columns to prevent implicit NxN expansion.
upstream=fullfile(buzcodeRoot,'detectors','detectStates','SleepScoreMaster');
source=fullfile(upstream,'ClusterStates_GetMetrics.m');original=fileread(source);
old=sprintf('\tignoretimeIDX = InIntervals(t_clus,ignoretime) | isnan(broadbandSlowWave) | isnan(thratio);');
assert(numel(strfind(original,old))==1,'Unexpected Buzcode metrics source; do not apply compatibility patch'); %#ok<STREMP>
replacement=sprintf(['    %% Local compatibility: match vectors by time bin, without implicit NxN expansion.\n' ...
 '    assert(numel(t_clus)==numel(broadbandSlowWave) && numel(t_clus)==numel(thratio) && numel(t_clus)==numel(t_thclu), ''Sleep metric time-bin lengths differ'');\n' ...
 '    ignored=InIntervals(t_clus(:),ignoretime);\n' ...
 '    ignoretimeIDX = ignored(:) | isnan(broadbandSlowWave(:)) | isnan(thratio(:));']);
patched=strrep(original,old,replacement);assert(~isfolder(outputDir),'Compatibility output already exists');mkdir(fullfile(outputDir,'private'));
fid=fopen(fullfile(outputDir,'ClusterStates_GetMetrics.m'),'w');assert(fid>0);fwrite(fid,patched);fclose(fid);
for name={'findpeaks_SleepScore.m','chkinputdatatype_SleepScore.m'}
 copyfile(fullfile(upstream,'private',name{1}),fullfile(outputDir,'private',name{1}));
end
end
