function run_cox_circular_shift(steps)
% Run only the four event-locked methods using the circular-shift null.
if nargin==0, steps=1:4; end
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here),here);
cfg = cox_shift_config();
run_cox_fig6(steps,cfg);
end
