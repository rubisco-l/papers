function verify_unified_regression(current,reference,sessions)
% Compare unchanged epoch-baseline output against a previous reference run.
% This regression checks selected contacts, masks and event rows exactly;
% saved automatic-state summaries are compared within floating tolerance.
if ischar(sessions)||isstring(sessions),sessions=cellstr(sessions);end
for i=1:numel(sessions)
 s=char(sessions{i});for region={'HPC','BLA'},r=region{1};for suffix={'channel_selection.csv','artifact_intervals.csv','epoch_candidates.csv','epoch_events.csv'},name=[r '_' suffix{1}];a=readtable(fullfile(current,s,name),'TextType','string');b=readtable(fullfile(reference,s,name),'TextType','string');assert(isequaln(a,b),'Regression differs: %s %s',s,name);end,end
 for stage={'sleep','rem','nrem'},name=['epoch_' stage{1} '_summary.csv'];a=readtable(fullfile(current,'summary',name),'TextType','string');ref=fullfile(reference,'summary',name);if ~isfile(ref),ref=fullfile(reference,name);end;b=readtable(ref,'TextType','string');a=a(a.session==string(s),:);b=b(b.session==string(s),:);assert(height(a)==1&&height(b)==1&&isequal(a.Properties.VariableNames,b.Properties.VariableNames));for j=2:width(a),assert(abs(a{1,j}-b{1,j})<1e-8,'Summary differs: %s %s',s,name);end,end
 fprintf('PASS: %s channel selections, masks, events and sleep/REM/NREM summaries.\n',s);
end
end
