function summarize_peak_cooccurrence(run)
% Equally weight complete session pairs within each rat; 3-rat sign flip.
arguments, run (1,1) string, end
in=fullfile(run,'summary.csv');assert(isfile(in)&&~isfile(fullfile(run,'rat_summary.csv')));T=readtable(in,'TextType','string');rats=unique(T.rat,'stable');R=table();S=table();
for region=["HPC" "BLA"]
 for window=[50 250 750]
  a=zeros(numel(rats),1);b=a;
  for i=1:numel(rats)
   q=T(T.rat==rats(i)&T.denominator_region==region&T.half_window_ms==window,:);sessions=unique(q.session,'stable');A=[];B=[];
   for j=1:numel(sessions)
    pre=q(q.session==sessions(j)&q.period=="pre",:);post=q(q.session==sessions(j)&q.period=="post",:);assert(height(pre)==1&&height(post)==1);if all(isfinite([pre.observed_fraction post.observed_fraction pre.shift_mean_fraction post.shift_mean_fraction])),A=[A;pre.observed_fraction pre.shift_mean_fraction];B=[B;post.observed_fraction post.shift_mean_fraction];end
   end
   if isempty(A),a(i)=NaN;b(i)=NaN;else,a(i)=mean(A(:,1)-A(:,2));b(i)=mean(B(:,1)-B(:,2));end
   for per=1:2,if per==1,v=A;label="pre";else,v=B;label="post";end;if isempty(v),o=NaN;n=NaN;else,o=mean(v(:,1));n=mean(v(:,2));end;R=[R;table(rats(i),label,region,window,size(v,1),o,n,o-n,'VariableNames',{'rat','period','denominator_region','half_window_ms','paired_sessions','observed_fraction','shift_mean_fraction','excess_fraction'})];end
  end
  d=b-a;d=d(isfinite(d));p=NaN;md=NaN;if ~isempty(d),n=numel(d);signs=2*(dec2bin(0:2^n-1,n)-'0')-1;z=signs*d/n;md=mean(d);p=mean(abs(z)>=abs(md)-8*eps(max(1,max(abs(z)))));end;S=[S;table(region,window,numel(d),md,p,'VariableNames',{'denominator_region','half_window_ms','n_rats','mean_excess_post_minus_pre','p_exact_two_sided'})];
 end
end
writetable(R,fullfile(run,'rat_summary.csv'));writetable(S,fullfile(run,'rat_prepost_tests.csv'));here=fileparts(mfilename('fullpath'));parent=fileparts(here);analysis_provenance(char(run),struct('source_summary',char(in),'method','paired session equal weight within rat','output',char(run)),{char(in)},{fullfile(here,'summarize_peak_cooccurrence.m');fullfile(parent,'analysis_provenance.m');fullfile(parent,'file_sha256.m')},'Exploratory exact sign-flip across rats, symmetry and independence assumed; n=3; no multiple-testing correction.','summary_provenance');disp(R);disp(S);
end
