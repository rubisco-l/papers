function run_all()
% Run all configured sessions; failures are reported without hiding successes.
T=readtable(fullfile(fileparts(mfilename('fullpath')),'control_candidates.csv'),'TextType','string');failed=strings(0,1);
for i=1:height(T)
 session=char(T.session(i));fprintf('\n=== %s ===\n',session);try,run_session(session);catch e,failed(end+1)=string(session);fprintf(2,'FAILED %s\n%s\n',session,getReport(e,'extended'));end
end
if ~isempty(failed),error('Sessions failed: %s',strjoin(failed,', '));end
end
