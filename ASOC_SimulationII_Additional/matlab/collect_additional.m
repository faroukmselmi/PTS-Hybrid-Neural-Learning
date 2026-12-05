function collect_additional(mode)
root=fullfile(fileparts(mfilename('fullpath')),'..','additional_results',mode);D=dir(fullfile(root,'*.mat'));T=table();
for i=1:numel(D),Q=load(fullfile(D(i).folder,D(i).name),'S');T=[T;Q.S];end
assert(~isempty(T),'No completed replications. Inspect FAILED files.');
keys={'Scenario','Alpha','Lambda','SampleSize','HiddenSize','Model'};metrics={'MAE_Y','MAE_m','RMSE_m','DSS','NLS'};
assert(height(unique(T(:,[keys,{'Replication'}])))==height(T),'Duplicate model/replication rows');
% Use the same first R=100 reference replications in sensitivity comparisons.
if strcmp(mode,'final'),rs=100;elseif strcmp(mode,'pilot'),rs=5;else,rs=1;end
Sens=T(T.Alpha==.5 & T.Lambda==1 & T.Replication<=rs,:);Oracle=T(T.Scenario=="A" & T.SampleSize==1000 & T.HiddenSize==16,:);
writetable(T,fullfile(root,'Detailed.csv'));summarize(T,'All');if ~isempty(Sens),summarize(Sens,'Sensitivity');end;if ~isempty(Oracle),summarize(Oracle,'Oracle');end
% Completion for all 12 planned cells (including cells not yet run).
C=table();
for scenario=["A","B"]
 for jj=1:3
  shapes=[.2 20;.5 1;.8 5];a=shapes(jj,1);l=shapes(jj,2);
  if jj~=2 && scenario=="B",continue;end
  cells=[1000 16];if jj==2,cells=[500 16;1000 8;1000 16;1000 32;5000 16];end
  for ii=1:size(cells,1)
   n=cells(ii,1);h=cells(ii,2);oracle=scenario=="A" && n==1000 && h==16;
   expected=rs;if oracle && strcmp(mode,'final'),expected=500;end
   F=T(T.Scenario==scenario & T.Alpha==a & T.Lambda==l & T.SampleSize==n & T.HiddenSize==h,:);
   completed=numel(unique(F.Replication));expectedModels=15+2*oracle+(n==1000 && h==16);
   C=[C;table(scenario,a,l,n,h,completed,expected,expectedModels,completed==expected && height(F)==expected*expectedModels,'VariableNames',{'Scenario','Alpha','Lambda','SampleSize','HiddenSize','Completed','Expected','ExpectedModels','Complete'})];
  end
 end
end
writetable(C,fullfile(root,'Completion.csv'));
% Paired model contrasts within design cell, plus paired sensitivity against reference.
P=table();[G,~]=findgroups(T(:,keys(1:5)));
for g=1:max(G)
 U=T(G==g,:);models=unique(U.Model);
 for j=1:numel(models)
  F=U(U.Model==models(j),:);
  for base=["CanonicalPTSGLM","OracleExpandedPTSGLM","FrozenBetaHybrid_MeanOnly","PTSGLM_VarianceOnly"]
   B=U(U.Model==base,:);if isempty(B)||models(j)==base,continue;end
   P=[P;contrast(F,B,base,'Model')];
  end
 end
end
if ~isempty(Sens)
 [G,~]=findgroups(Sens(:,{'Scenario','Model'}));
 for g=1:max(G)
  U=Sens(G==g,:);B=U(U.SampleSize==1000 & U.HiddenSize==16,:);if isempty(B),continue;end
  [H,~]=findgroups(U(:,{'SampleSize','HiddenSize'}));
  for h=1:max(H),F=U(H==h,:);if F.SampleSize(1)==1000&&F.HiddenSize(1)==16,continue;end;P=[P;contrast(F,B,"Reference_n1000_h16",'Sensitivity')];end
 end
end
if ~isempty(P),writetable(P,fullfile(root,'PairedContrasts.csv'));end
 function summarize(U,name)
  [g,K]=findgroups(U(:,keys));A=K;A.Completed=splitapply(@numel,U.Replication,g);
  for mm=metrics,met=mm{1};A.([met '_Mean'])=splitapply(@mean,U.(met),g);A.([met '_MCSE'])=splitapply(@(x)std(x)/sqrt(numel(x)),U.(met),g);end
  writetable(A,fullfile(root,[name '_Aggregate.csv']));
 end
 function Q=contrast(F,B,base,kind)
  [ok,loc]=ismember(F.Replication,B.Replication);F=F(ok,:);loc=loc(ok);Q=table();if isempty(F),return;end
  for mm=metrics,met=mm{1};bv=B.(met);d=F.(met)-bv(loc);n=numel(d);se=NaN;if n>1,se=std(d)/sqrt(n);end
   row=F(1,keys);row.Baseline=base;row.ContrastType=string(kind);row.Metric=string(met);row.RPaired=n;row.MeanDifference=mean(d);row.MCSE=se;row.CI95Lower=mean(d)-1.96*se;row.CI95Upper=mean(d)+1.96*se;Q=[Q;row];
  end
 end
end
