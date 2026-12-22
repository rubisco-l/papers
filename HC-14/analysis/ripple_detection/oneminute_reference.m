function ref=oneminute_reference(cfg,pilot,session)
% Read reference mapping produced at candidate selection; retain older pilot fallback.
file=fullfile(pilot,'reference_manifest.csv');
if isfile(file)
 T=readtable(file,'FileType','text','Delimiter',',','ReadVariableNames',true,'TextType','string');hit=T(T.session==string(session),:);assert(height(hit)==1,'Reference manifest missing/ambiguous');ref=char(hit.reference_run);
else
 ref=fullfile(cfg.result_root,'fig4c_clean_baseline_five_sessions_20261118_02',session);
end
assert(isfolder(ref),'Reference run not found');
end
