function cfg=config()
here=fileparts(mfilename('fullpath'));cfg.root=fileparts(fileparts(fileparts(here)));cfg.data_root=getenv('HC14_DATA_ROOT');cfg.input_run=getenv('HC14_COOCC_INPUT');cfg.output=getenv('HC14_OUTPUT_DIR');cfg.manifest=fullfile(fileparts(here),'session_manifest.csv');cfg.n_shifts=1000;cfg.seed=20261204;cfg.minimum_shift_s=30;cfg.clean_margin_s=.75;cfg.window_ms=[50 250 750];assert(isfolder(cfg.input_run)&&isfolder(cfg.data_root)&&~isempty(cfg.output)&&~isfolder(cfg.output));
end
