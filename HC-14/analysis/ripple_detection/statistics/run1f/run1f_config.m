function c=run1f_config()
% Configure the paired cohort, detector and spectral correction.
here=fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(here),'paired8'));
c=paired8_config(); c.here=here; c.previous=c.out;
c.out=fullfile(c.results,'bla_hpc_run_1f_18sessions_20261214_01');
c.det=fullfile(c.out,'run_detection');
c.periods=fullfile(c.results,'peak_cooccurrence_18_prepost_20261212_01','Buzcode','epoch_periods.csv');
c.buz=getenv('HC14_BUZCODE_ROOT');
if isempty(c.buz)
    c.buz=fullfile(fileparts(getenv('HC14_INFO_ROOT')),'analysis','phase2_hpc_bla_coripple','code','vendor','buzcode_minimal');
end
c.jump=1000; c.maskPad=1; c.search=[100 250]; c.minPeak=.2;
c.minProm=.2; c.smoothHz=4;
addpath(c.base,genpath(c.buz));
addpath(fullfile(c.root,'analysis','fig4c','compat'),fullfile(c.root,'analysis','fig2c_batch','compat'));
end
