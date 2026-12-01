function sim_collect(name,outdir)
% Collect the nine main Simulation II models from completed checkpoints.
assert(strcmp(name,'SimulationII'),'This collector supports Simulation II only.');
D=dir(fullfile(outdir,[name '_*.mat'])); T=table();
models=["InterceptOnlyPoisson","PoissonGLM","NB2GLM","PoissonNeural", ...
 "NB2Neural","CanonicalPTSGLM","FrozenBetaHybrid","AlternatingHybrid","PurePTSNeural"];
for i=1:numel(D)
 Q=load(fullfile(D(i).folder,D(i).name),'S');
 if isfield(Q,'S'), T=[T;Q.S(ismember(string(Q.S.Model),models),:)]; end %#ok<AGROW>
end
assert(~isempty(T),'No completed replications.');
keys={'Scenario','DGP','Alpha','Lambda','SampleSize','HiddenSize'};
[G,~]=findgroups(T(:,keys));
C=table(); RR=table();
[~,mode]=fileparts(outdir); o=sim2_settings(mode);
for g=1:max(G)
 U=T(G==g,:); row=U(1,keys);
 counts=zeros(size(models));
 for j=1:numel(models)
  F=U(string(U.Model)==models(j),:);
  assert(numel(unique(F.Replication))==height(F),'Duplicate replication/model rows.');
  counts(j)=height(F);
 end
 row.Completed=min(counts); row.Expected=o.R; row.Complete=all(counts==o.R);
 C=[C;row]; %#ok<AGROW>
 for base=["PoissonGLM","PoissonNeural","CanonicalPTSGLM"]
  B=U(string(U.Model)==base,:);
  for nm=models
   if nm==base,continue;end
   F=U(string(U.Model)==nm,:);
   [ok,loc]=ismember(F.Replication,B.Replication);F=F(ok,:);loc=loc(ok);
   if isempty(F),continue;end
   for met=["MAE_Y","MAE_m","DSS","NLS"]
    bv=B.(met); d=F.(met)-bv(loc); d=d(isfinite(d)); n=numel(d);
    se=NaN;if n>=2,se=std(d)/sqrt(n);end
    r=F(1,keys);r.Model=nm;r.Baseline=base;r.Metric=met;r.RPaired=n;
    r.MeanDifference=mean(d);r.MCSE=se;r.CI95Lower=mean(d)-1.96*se;r.CI95Upper=mean(d)+1.96*se;
    RR=[RR;r]; %#ok<AGROW>
   end
  end
 end
end
A=sim2_aggregate_r500(T);
writetable(T,fullfile(outdir,[name '_Detailed.csv']));
writetable(A,fullfile(outdir,[name '_Aggregate.csv']));
writetable(C,fullfile(outdir,[name '_Completion.csv']));
writetable(RR,fullfile(outdir,[name '_PairedMCIntervals.csv']));
if height(C)~=numel(o.scenarios)*size(o.shapePairs,1)*numel(o.dgps) || any(~C.Complete)
 warning('Incomplete simulation configurations.');
end
end
