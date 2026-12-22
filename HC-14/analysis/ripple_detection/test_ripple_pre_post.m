function test_ripple_pre_post(hpcRun, blaRun, out)
% Test the mean of within-rat Pre/Post rate differences by exact sign flips.
% Average complete session pairs within each rat and flip entire rat effects.
% Two-sided inference assumes independent rats and symmetric null effects.

arguments
    hpcRun (1,1) string
    blaRun (1,1) string
    out (1,1) string
end
assert(~isfolder(out) && ~isfile(out), 'Provide an unused output path.');
reportDirs = [hpcRun, blaRun];
provenanceFiles = fullfile(reportDirs, 'provenance.json');
hpcSource = jsondecode(fileread(provenanceFiles(1)));
blaSource = jsondecode(fileread(provenanceFiles(2)));
assert(strcmp(hpcSource.config.source_run, blaSource.config.source_run), ...
    'HPC and BLA reports must use the same unified source run.');
sourceFile = fullfile(hpcSource.config.source_run, 'detection_provenance.json');
source = jsondecode(fileread(sourceFile));
sessions = string({source.config.records.session})';
rats = string({source.config.records.rat})';
animals = unique(rats, 'stable');
assert(~isempty(animals) && numel(animals) <= 20, ...
    'Exact sign flips require between 1 and 20 rats.');
regions = ["HPC", "BLA"];
stages = ["NREM", "REM"];
inputFiles = [sourceFile; provenanceFiles(:)];
tests = table();
animalEffects = table();

for r = 1:numel(regions)
    for stage = stages
        reportFile = fullfile(reportDirs(r), lower(regions(r)) + "_pre_post_" + lower(stage) + ".csv");
        inputFiles(end+1, 1) = reportFile;
        report = readtable(reportFile, TextType='string');
        [found, idx] = ismember(sessions, report.session);
        assert(all(found) && isequal(sort(report.session), sort([sessions; "Pooled"])), ...
            'Pre/Post report does not match the unified session list.');
        pre = report.pre_events_per_hour(idx);
        post = report.post_events_per_hour(idx);
        complete = isfinite(pre) & isfinite(post);
        n = numel(animals);
        nSessions = zeros(n, 1);
        ratPre = NaN(n, 1);
        ratPost = NaN(n, 1);
        for a = 1:n
            include = complete & rats == animals(a);
            nSessions(a) = nnz(include);
            ratPre(a) = mean(pre(include));
            ratPost(a) = mean(post(include));
        end
        ratDelta = ratPost - ratPre;
        eligible = nSessions > 0;
        delta = ratDelta(eligible);
        nPairs = numel(delta);
        observed = mean(delta);
        p = NaN;
        if nPairs > 0
            signs = 2 * (dec2bin(0:2^nPairs-1, nPairs) - '0') - 1;
            null = (signs * delta) / nPairs;
            tolerance = 8 * eps(max(1, max(abs(null))));
            p = mean(abs(null) >= abs(observed) - tolerance);
        end
        tests = [tests; table(regions(r), stage, nPairs, sum(nSessions), ...
            mean(ratPre(eligible)), mean(ratPost(eligible)), observed, p, ...
            VariableNames={'region', 'stage', 'paired_rats', 'paired_sessions', ...
            'pre_rate', 'post_rate', 'mean_post_minus_pre', 'p_exact'})];
        animalEffects = [animalEffects; table(repmat(regions(r), n, 1), repmat(stage, n, 1), ...
            animals, nSessions, ratPre, ratPost, ratDelta, ...
            VariableNames={'region', 'stage', 'rat', 'paired_sessions', ...
            'pre_rate', 'post_rate', 'post_minus_pre'})];
    end
end

tests.p_holm = NaN(height(tests), 1);
finite = find(isfinite(tests.p_exact));
[pSorted, order] = sort(tests.p_exact(finite));
tests.p_holm(finite(order)) = cummax(min(1, (numel(finite):-1:1)' .* pSorted));
mkdir(out);
writetable(tests, fullfile(out, 'paired_tests.csv'));
writetable(animalEffects, fullfile(out, 'rat_effects.csv'));
here = fileparts(mfilename('fullpath'));
code = {'test_ripple_pre_post.m'; 'analysis_provenance.m'; 'file_sha256.m'};
analysis_provenance(char(out), struct('source_run', hpcSource.config.source_run, ...
    'hpc_report', hpcRun, 'bla_report', blaRun, 'output', out, 'rats', animals), ...
    cellstr(inputFiles), fullfile(here, code), ...
    ['Within-session Post minus Pre rates, averaged over complete pairs within each rat. ' ...
     'Statistic: mean of independent rat effects; exact two-sided sign flips assume symmetry under the null. ' ...
     'Holm adjustment across the four region/state contrasts. The paired session marker plot is descriptive.']);
disp(tests);
end
