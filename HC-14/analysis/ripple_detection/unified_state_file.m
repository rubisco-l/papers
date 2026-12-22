function p=unified_state_file(source,session,index)
% Accept legacy shared root or per-session state file paths.
if iscell(source),p=source{index};else,p=fullfile(source,session,'states_1s.csv');end
end
