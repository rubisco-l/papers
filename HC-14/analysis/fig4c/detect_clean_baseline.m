function detect_clean_baseline(session,opts)
% Compatibility entry: delegate to the maintained standard detector.
if nargin<1,session='Rat08-20130708';end
if nargin<2,opts=struct();end
here=fileparts(mfilename('fullpath'));addpath(fullfile(fileparts(here),'ripple_detection'));ripple_detect_core(session,opts);
end
