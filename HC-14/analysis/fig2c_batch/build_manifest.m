function manifest=build_manifest(cfg)
% Inventory every session containing at least one BLA cell, independent of availability.
codeDir=fileparts(mfilename('fullpath'));rows=struct([]);
for rat=cfg.rats
 label=sprintf('Rat%02d',rat);info=fullfile(cfg.infoRoot,[label '-Info']);r=load(fullfile(info,[label '-StatesFR.mat']));fr=r.StatesFR;
 if rat==8
  q=load(fullfile(info,'sessions.mat')); sessions=q.sessions; m=readtable(fullfile(codeDir,'rat08_bla_shanks.csv'));pairs=[m.session m.shank];
 elseif rat==10
  sessions=cellstr(splitlines(string(fileread(fullfile(info,[label '-SessionList'])))));sessions=sessions(~cellfun(@isempty,sessions));q=load(fullfile(info,'Structures','BLA.mat'));pairs=unique(double(q.BLA),'rows');
 else,error('Add an explicit metadata profile for Rat%02d',rat);end
 for i=1:numel(sessions)
  [~,name]=fileparts(strtrim(sessions{i})); if isempty(name),continue;end
  cells=fr(fr(:,2)==i,:);isBLA=ismember(double(cells(:,2:3)),pairs,'rows');cells=cells(isBLA,:); if isempty(cells),continue;end
  sh=unique(cells(:,3))';dirpath=fullfile(cfg.dataRoot,label,name);stem=fullfile(dirpath,name);good=isfile([stem '.lfp'])&&isfile([stem '.xml'])&&isfile([stem '.cat.evt']);
  for j=sh,good=good&&isfile(sprintf('%s.res.%d',stem,j))&&isfile(sprintf('%s.clu.%d',stem,j));end
  x=struct('rat',rat,'session_index',i,'session_name',string(name),'bla_shanks',strjoin(string(sh),';'),'expected_cells',height(array2table(cells)),'data_complete',logical(good));rows=[rows;x]; %#ok<AGROW>
 end
end
manifest=struct2table(rows);
end
