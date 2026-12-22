function verify_overlap_matlab(current,reference)
% Compare all result counts, keys and pair integrity to previous run.
A=readtable(fullfile(current,'summary.csv'),'TextType','string');B=readtable(fullfile(reference,'summary.csv'),'TextType','string');keys={'session','baseline','stage','method','threshold_ms'};A=sortrows(A,keys);B=sortrows(B,keys);assert(height(A)==height(B)&&isequal(A(:,keys),B(:,keys)));fields={'hpc','bla','matched_hpc','matched_bla'};for i=1:numel(fields),assert(isequaln(A.(fields{i}),B.(fields{i})),fields{i});end
p=readtable(fullfile(current,'pairs_overlap25.csv'),'TextType','string');assert(all(p.overlap_ms>25+1e-9));[G,~,~,~,~,~]=findgroups(p.session,p.baseline,p.stage,p.epoch,p.state);for g=1:max(G),q=p(G==g,:);assert(numel(unique(q.hpc_id))==height(q)&&numel(unique(q.bla_id))==height(q));end;test_core_matching();fprintf('PASS: %d summary rows and event-pair uniqueness\n',height(A));
end
