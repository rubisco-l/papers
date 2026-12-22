function render_cox_fig6(steps)
% Redraw figures from the unchanged MATLAB result checkpoints.
if nargin==0, steps=1:5; end
cfg = config();
addpath(fullfile(cfg.here,'shared'));
for step=steps
    out = fullfile(cfg.output,cfg.methods(step));
    files = dir(fullfile(out,'Rat*.mat'));
    for j=1:numel(files)
        saved = load(fullfile(files(j).folder,files(j).name),'d','row');
        cox_plot(saved.d,saved.row,out,cfg);
    end
end
end
