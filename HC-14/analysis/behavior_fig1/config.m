function cfg = config()
% Inputs and thresholds for the HC-14 Fig. 1 behavior workflow.
cfg.root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cfg.dataRoot = string(getenv('HC14_DATA_ROOT'));
cfg.previousRoot = string(getenv('HC14_PREVIOUS_DATA_ROOT'));
cfg.output = string(getenv('HC14_BEHAVIOR_OUTPUT'));
cfg.scope = string(getenv('HC14_BEHAVIOR_SCOPE'));
if cfg.scope == "", cfg.scope = "pilot"; end
cfg.sessions = table( ...
    ["Rat10-20140620"; "Rat11-20150321"], ...
    ["Rat10-20140619"; "Rat11-20150319"], ...
    'VariableNames', {'session','previous_session'});
cfg.manifest = "";
switch cfg.scope
    case "pilot"
    case "nine"
        cfg.manifest = string(fullfile(cfg.root,"analysis","ripple_detection","session_manifest.csv"));
        manifest = readtable(cfg.manifest,'TextType','string','Delimiter',',');
        previous = table( ...
            ["Rat08-20130708"; "Rat08-20130709"; "Rat08-20130710"; ...
             "Rat10-20140619"; "Rat10-20140620"; "Rat10-20140622"; ...
             "Rat11-20150321"; "Rat11-20150323"; "Rat11-20150325"], ...
            [""; "Rat08-20130708"; "Rat08-20130709"; ...
             ""; "Rat10-20140619"; "Rat10-20140620"; ...
             "Rat11-20150319"; "Rat11-20150321"; "Rat11-20150324"], ...
            'VariableNames',{'session','previous_session'});
        [known,order] = ismember(manifest.session,previous.session);
        assert(all(known) && numel(unique(order)) == height(previous), ...
            'Check the mapping of the current nine-session manifest to previous training days.');
        cfg.sessions = previous(order,:);
    otherwise
        error('Unknown HC14_BEHAVIOR_SCOPE: %s',cfg.scope);
end
% FindRunEpochs.batch assigns subsessions 2 and 4 as training and post-test.
cfg.epochOverride = struct('session',"Rat08-20130708",'rows',[NaN 2 4]);
cfg.cmPerPixel = 0.43;
cfg.lapSpanCm = 150;
cfg.zoneCm = 20;
cfg.zoneChecksCm = [10 20 30];
cfg.centerChecksCm = [-5 0 5];
cfg.controlOffsetCm = 40;
cfg.maxInterpS = 0.20;
cfg.positionMedianFrames = 5;
cfg.speedSigmaFrames = 5;
cfg.pauseSpeed = 5;
cfg.minPauseS = 0.25;
cfg.minExcursionCm = 15;
cfg.minZoneFrames = 4;
cfg.minMatchedLaps = 3;
cfg.maxEarlyLaps = 5;
cfg.exploratoryLaps = 2;
cfg.minPuffGroups = 3;
cfg.puffRepeatS = 6;
cfg.directionLookbackS = [1.0 0.15];
cfg.minApproachDxCm = 4;
cfg.minDirectionAgreement = 0.75;
cfg.maxPuffMadCm = 8;
cfg.maxEndpointsDifferenceCm = 12;
cfg.qcWindowS = 1.2;
cfg.figureResolution = 170;
end
