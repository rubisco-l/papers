function c=paired8_config()
% Return input batches, optional session subset and common extraction settings.
c.here=fileparts(mfilename('fullpath'));
c.base=fileparts(fileparts(c.here));
c.root=fileparts(fileparts(c.base));
c.data=getenv('HC14_DATA_ROOT');
c.results=fullfile(c.root,'result','ripple_detection');
c.out=fullfile(c.results,'bla_hpc_8metrics_18sessions_20261213_01');
c.runs={'nrem_selection_detection_nine_20261203_01','buz_nrem_extension_20261211_02'};
c.manifests={'session_manifest.csv','session_manifest_20261211.csv'};
c.sessions=string.empty; % Empty selects all dual-region sessions.
c.flag="Rat08-20130712";
c.fs=1250; c.pass=[100 200]; c.order=3; c.padding=.12;
c.band=[50 300]; c.half=.125; c.nfft=2048;
c.metrics=["rate_min","duration_ms","power_sd","amplitude_uv", ...
    "peak_hz","cycles","bandwidth_hz","entropy"];
end
