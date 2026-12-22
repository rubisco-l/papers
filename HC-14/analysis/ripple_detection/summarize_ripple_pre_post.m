function summarize_ripple_pre_post(run, out, region, eventSource, options)
% Compare saved HPC or BLA events before and after the main behavioral run.
% Reports automatic NREM, REM and total sleep exposure, including masked time.
% Inputs are a completed run_unified directory and a new output directory.
% Use eventSource="author" with HPC to plot the raw author ripple annotations.
% IncludeSleepOverview also saves a stage summary and a total-sleep plot.

arguments
    run (1,1) string
    out (1,1) string
    region (1,1) string {mustBeMember(region, ["HPC", "BLA"])}
    eventSource (1,1) string {mustBeMember(eventSource, ["detected", "author"])} = "detected"
    options.IncludeSleepOverview (1,1) logical = false
end
assert(isfolder(run) && ~isfolder(out) && ~isfile(out), ...
    'Provide a completed source run and an unused output path.');
prefix = lower(region) + "_pre_post";
countField = lower(region) + "_events";
isAuthor = eventSource == "author";
plotTitle = region + " event rates before and after the main run";
eventNote = "Events from the unified detector after regional artifact screening.";
if isAuthor
    assert(region == "HPC", 'Author ripple annotations are used for HPC.');
    prefix = "author_" + prefix;
    plotTitle = "Author-labeled HPC ripple rates before and after the main run";
    eventNote = "Raw author .rip.evt labels, without applying the project artifact mask.";
end

provenanceFile = fullfile(run, 'detection_provenance.json');
source = jsondecode(fileread(provenanceFile));
cfg = source.config;
if ~isAuthor && isfield(cfg, 'detector') && strcmp(cfg.detector, 'fmatoolbox')
    plotTitle = "FMAToolbox " + plotTitle;
end
assert(any(strcmp(cfg.baselines, 'epoch')), 'The source run must include the epoch baseline.');
sessions = string(cfg.sessions(:));
states = [3 5];
stages = ["nrem", "rem", "sleep"];
priorFiles = fullfile(run, 'summary', "epoch_" + stages + "_summary.csv");
counts = zeros(numel(sessions), 2, numel(states));
seconds = zeros(size(counts));
inputFiles = [provenanceFile; priorFiles(:)];

for i = 1:numel(sessions)
    session = sessions(i);
    sessionDir = fullfile(run, session);
    stateFile = string(cfg.state_files{i});
    paramsFile = fullfile(sessionDir, region + "_parameters.json");
    stem = fullfile(cfg.data, cfg.records(i).rat, session, session);
    catFile = stem + ".cat.evt";
    st = readtable(stateFile);
    parameters = jsondecode(fileread(paramsFile));
    epochs = parameters.intervals;
    period = sleep_periods(catFile, epochs);

    if isAuthor
        eventsFile = stem + ".rip.evt";
        events = read_author_ripples(eventsFile);
        % Label peaks in the saved sleep epochs. Peaks outside them stay at 0.
        eventEpoch = zeros(height(events), 1);
        for e = 1:size(epochs, 1)
            inside = events.peak_s >= epochs(e, 1) & events.peak_s < epochs(e, 2);
            assert(~any(eventEpoch(inside)), 'Sleep epochs overlap at an author event peak.');
            eventEpoch(inside) = e;
        end
    else
        eventsFile = fullfile(sessionDir, region + "_epoch_events.csv");
        events = readtable(eventsFile);
        eventEpoch = events.epoch;
        assert(all(ismember(eventEpoch, 1:size(epochs, 1))), 'Invalid event epoch.');
        assert(all(events.peak_s >= epochs(eventEpoch, 1) & ...
            events.peak_s < epochs(eventEpoch, 2)), 'Event peak is outside its epoch.');
    end
    inputFiles = [inputFiles; stateFile; paramsFile; eventsFile; catFile];
    eventState = state_at_peaks(events.peak_s, st);
    for k = 1:numel(states)
        bins = st.buz_state == states(k);
        for e = 1:size(epochs, 1)
            a = max(st.start_s(bins), epochs(e, 1));
            b = min(st.end_s(bins), epochs(e, 2));
            p = period(e);
            seconds(i, p, k) = seconds(i, p, k) + sum(max(0, b - a));
            counts(i, p, k) = counts(i, p, k) + nnz(eventState == states(k) & eventEpoch == e);
        end
    end
end

counts = cat(3, counts, sum(counts, 3));
seconds = cat(3, seconds, sum(seconds, 3));
results = cell(size(stages));
for k = 1:numel(stages)
    prior = readtable(priorFiles(k), TextType='string');
    assert(isequal(sessions, prior.session), 'Source run and summary session lists differ.');
    if ~isAuthor
        assert(isequal(sum(counts(:, :, k), 2), prior.(countField)), ...
            'Pre and Post counts must sum to the source %s count.', stages(k));
    end
    assert(all(abs(sum(seconds(:, :, k), 2) / 3600 - prior.duration_hours) < 1e-9), ...
        'Pre and Post exposure must sum to the source %s duration.', stages(k));
    results{k} = rate_table(sessions, counts(:, :, k), seconds(:, :, k));
end

mkdir(out);
diary(fullfile(out, 'matlab.log'));
logCleanup = onCleanup(@() diary('off'));
files = prefix + ["_nrem.csv", "_rem.csv", ".csv"];
for k = 1:(numel(stages) - isAuthor)
    writetable(results{k}, fullfile(out, files(k)));
end
rats = string({cfg.records.rat})';
plot_rates(results(1:2), ["NREM", "REM"], rats, region, plotTitle, fullfile(out, prefix + ".png"));
if options.IncludeSleepOverview
    summary = sleep_summary(results, stages);
    writetable(summary, fullfile(out, prefix + "_sleep_summary.csv"));
    plot_rates(results(3), "Total sleep (NREM + REM)", rats, region, plotTitle, ...
        fullfile(out, prefix + "_sleep.png"));
end
here = fileparts(mfilename('fullpath'));
code = {'summarize_ripple_pre_post.m'; 'state_at_peaks.m'; 'analysis_provenance.m'; 'file_sha256.m'};
if isAuthor, code{end+1} = 'read_author_ripples.m'; end
analysis_provenance(char(out), struct('source_run', run, 'output', out, 'sessions', sessions, ...
    'region', region, 'event_source', eventSource, 'include_sleep_overview', options.IncludeSleepOverview), ...
    cellstr(inputFiles), fullfile(here, code), ...
    [char(eventNote) ' Event state is assigned by peak time and automatic sleep stage. ' ...
     'Pre and Post lie before and after the main run. Full state exposure includes masked time. ' ...
     'Pooled rate is total events divided by total exposure.']);
fprintf('PASS: %d sessions; Pre/Post durations match the source NREM, REM and Sleep summaries.\n', ...
    numel(sessions));
end

function summary = sleep_summary(results, stages)
% Combine the Pre/Post count and exposure into a wide session-by-stage table.
summary = table(results{1}.session, VariableNames={'session'});
for k = [3 1 2]
    rows = results{k};
    hours = rows.pre_hours + rows.post_hours;
    events = rows.pre_events + rows.post_events;
    summary.(stages(k) + "_hours") = hours;
    summary.(stages(k) + "_events") = events;
    rate = events ./ hours;
    rate(hours == 0) = NaN;
    summary.(stages(k) + "_events_per_hour") = rate;
end
end

function results = rate_table(sessions, counts, seconds)
hours = [seconds; sum(seconds, 1)] / 3600;
counts = [counts; sum(counts, 1)];
rates = counts ./ hours;
rates(hours == 0) = NaN;
change = rates(:, 2) - rates(:, 1);
change_pct = 100 * change ./ rates(:, 1);
change_pct(rates(:, 1) == 0) = NaN;
results = table([sessions; "Pooled"], hours(:, 1), counts(:, 1), rates(:, 1), ...
    hours(:, 2), counts(:, 2), rates(:, 2), change, change_pct, ...
    VariableNames={'session', 'pre_hours', 'pre_events', 'pre_events_per_hour', ...
    'post_hours', 'post_events', 'post_events_per_hour', 'change_events_per_hour', 'change_pct'});
end

function period = sleep_periods(catFile, epochs)
lines = strip(readlines(catFile));
lines(lines == "") = [];
tokens = regexp(cellstr(lines), '^(\S+)\s+(beginning|end) of (.+)$', 'tokens', 'once');
assert(mod(numel(tokens), 2) == 0 && all(~cellfun(@isempty, tokens)), ...
    'Invalid event records in %s.', catFile);
entry = string(vertcat(tokens{:}));
labels = lower(entry(1:2:end, 3));
assert(all(entry(1:2:end, 2) == "beginning") && all(entry(2:2:end, 2) == "end") && ...
    all(labels == lower(entry(2:2:end, 3))), 'Mismatched event boundaries.');
times = reshape(str2double(entry(:, 1)) / 1000, 2, [])';
assert(all(times(:, 1) < times(:, 2)), 'Invalid event intervals.');
sleep = endsWith(labels, ["-sleep", "-presleep", "-postsleep"]);
assert(isequal(times(sleep, :), epochs), 'Sleep labels do not match the detection epochs.');
main = endsWith(labels, "-run") & times(:, 1) >= min(epochs(:, 2)) & ...
    times(:, 2) <= max(epochs(:, 1));
assert(nnz(main) == 1, 'Expected one main run between the sleep epochs.');
pre = epochs(:, 2) <= times(main, 1);
post = epochs(:, 1) >= times(main, 2);
sleepLabels = labels(sleep);
assert(all(xor(pre, post)) && any(pre) && any(post) && ...
    all(pre(endsWith(sleepLabels, "-presleep"))) && all(post(endsWith(sleepLabels, "-postsleep"))), ...
    'Pre/Post assignment disagrees with recording labels or overlaps the main run.');
period = 1 + double(post);
end

function plot_rates(results, stageNames, rats, region, plotTitle, path)
% Save a PNG with one panel per rate table and consistent session markers.
nPanels = numel(results);
fig = figure(Visible='off', Color='white', Position=[100 100 360+380*nPanels 660]);
figureCleanup = onCleanup(@() close(fig));
layout = tiledlayout(fig, 1, nPanels, Padding='loose', TileSpacing='compact');
ink = [0.12 0.17 0.24];
title(layout, plotTitle, ...
    FontName='Arial', FontSize=14 + 3*nPanels, Color=ink);
ylabel(layout, region + " event rate (events/h)", FontName='Arial', FontSize=12, Color=ink);
animals = unique(rats, 'stable');
n = numel(rats);
palette = lines(numel(animals));
firstColors = [0.12 0.34 0.68; 0.74 0.29 0.10; 0.12 0.48 0.39];
nColors = min(size(firstColors, 1), size(palette, 1));
palette(1:nColors, :) = firstColors(1:nColors, :);
markers = 'os^dv><ph';
offsets = linspace(-0.145, 0.145, n);
if n == 1, offsets = 0; end
group = repmat([1 2], n, 1);
legendMarks = gobjects(n, 1);
for k = 1:nPanels
    ax = nexttile(layout);
    ax.Color = 'white';
    ax.FontName = 'Arial';
    ax.FontSize = 11;
    ax.XColor = ink;
    ax.YColor = ink;
    ax.YAxis.Exponent = 0;
    ax.TickDir = 'out';
    grid(ax, 'on');
    ax.XGrid = 'off';
    ax.GridColor = [0.69 0.73 0.78];
    hold(ax, 'on');

    row = results{k}(1:n, :);
    rates = [row.pre_events_per_hour, row.post_events_per_hour];
    valid = isfinite(rates);
    if any(valid, 'all')
        boxchart(ax, group(valid), rates(valid), BoxFaceColor=[0.39 0.45 0.53], ...
            BoxFaceAlpha=0.22, BoxWidth=0.38, MarkerStyle='none', HandleVisibility='off');
    end
    for i = 1:n
        color = palette(animals == rats(i), :);
        earlier = nnz(rats(1:i-1) == rats(i));
        shape = markers(1 + mod(earlier, numel(markers)));
        x = [1 2] + offsets(i);
        plot(ax, x, rates(i, :), Color=0.45*color + 0.55, LineWidth=1.4, HandleVisibility='off');
        mark = scatter(ax, x, rates(i, :), 55, color, shape, 'filled', ...
            MarkerEdgeColor='white', LineWidth=0.7, Clipping='off');
        if k == 1, legendMarks(i) = mark; end
    end
    xlim(ax, [0.58 2.42]);
    xticks(ax, [1 2]);
    xticklabels(ax, {'Pre', 'Post'});
    ylim(ax, [0, max([1; 1.08 * rates(valid)])]);
    title(ax, stageNames(k), Color=ink, FontSize=14);
    if k == 1, legendAxes = ax; end
end
lg = legend(legendAxes, legendMarks, cellstr(results{1}.session(1:n)), ...
    NumColumns=3, Box='off', FontName='Arial', FontSize=9, TextColor=ink);
lg.Layout.Tile = 'south';
fig.PaperPositionMode = 'auto';
fig.InvertHardcopy = 'off';
print(fig, path, '-dpng', '-r180');
end
