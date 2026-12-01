function sim_collect(name,outdir)
% Assemble only completed replications; failed ones are counted in a
% separate completion report and never silently replaced or imputed.
D=dir(fullfile(outdir,[name '_*.mat']));T=table();
for i=1:numel(D)
 Q=load(fullfile(D(i).folder,D(i).name));
 if isfield(Q,'S'),T=[T;Q.S];end %#ok<AGROW>
end
if isempty(T),error('No successful replications found.');end
writetable(T,fullfile(outdir,[name '_Detailed.csv']));
 [G,dgp,link,a,l,model]=findgroups(T.DGP,T.LinkDesign,T.Alpha,T.Lambda,T.Model);
 A=table(dgp,link,a,l,model,splitapply(@numel,T.MAE_Y,G),...
  splitapply(@mean,T.MAE_Y,G),splitapply(@mean,T.MAE_TrueMean,G),...
  splitapply(@mean,T.NBkEstimate,G),...
  splitapply(@mean,T.DSS,G),splitapply(@mean,T.Pearson,G),...
  splitapply(@mean,T.BetaErrorNorm,G),splitapply(@mean,T.EulerMaxPsiError,G),...
  splitapply(@mean,T.NLS,G),splitapply(@mean,T.RefCoverage90,G),...
  splitapply(@mean,T.CoverageMissing,G),splitapply(@mean,T.TrueDispersion,G),...
  splitapply(@mean,T.ObservedZero,G),splitapply(@mean,T.PredictedZero,G),...
  splitapply(@mean,T.ObservedTail5,G),splitapply(@mean,T.ObservedTail10,G),...
  splitapply(@mean,T.PredictedTail5,G),splitapply(@mean,T.PredictedTail10,G),...
  splitapply(@mean,T.VarianceRatioQ1,G),splitapply(@mean,T.VarianceRatioQ2,G),...
  splitapply(@mean,T.VarianceRatioQ3,G),splitapply(@mean,T.VarianceRatioQ4,G),...
  splitapply(@mean,T.VarianceRatioQ5,G),...
 'VariableNames',{'DGP','LinkDesign','Alpha','Lambda','Model','R','MeanMAE_Y','MeanMAE_TrueMean','MeanNBkEstimate','MeanDSS','MeanPearson','MeanBetaError',...
 'MeanEulerMaxPsiError','MeanNLS','ReferenceCoverage90','CoverageMissing',...
 'TrueDispersion','ObservedZero','PredictedZero','ObservedTail5','ObservedTail10','PredictedTail5','PredictedTail10',...
 'VarianceRatioQ1','VarianceRatioQ2','VarianceRatioQ3','VarianceRatioQ4','VarianceRatioQ5'});
writetable(A,fullfile(outdir,[name '_Aggregate.csv']));
% Paired MC confidence intervals use independent replication as unit.
 groupKeys={'DGP','LinkDesign','Alpha','Lambda'};
 metrics={'MAE_Y','MAE_TrueMean','DSS','NLS','RefCoverage90','Pearson'};
[G,~]=findgroups(T(:,groupKeys));
RR=table();
for g=1:max(G)
 U=T(G==g,:);baselines={'ExactCanonicalPTS'};
 for ibase=1:numel(baselines)
 base=baselines{ibase};
 B=U(U.Model==base,:);
 competitors=unique(U.Model,'stable');
 for j=1:numel(competitors)
  nm=competitors(j);if nm==base,continue;end
  F=U(U.Model==nm,:);
  [ok,loc]=ismember(F.Replication,B.Replication);F=F(ok,:);loc=loc(ok);
  for t=1:numel(metrics)
   met=metrics{t};if isempty(F),continue;end
   bvals=B.(met);d=F.(met)-bvals(loc);d=d(isfinite(d));n=numel(d);
   if n>=2,se=std(d)/sqrt(n);else,se=NaN;end
   baseRow=F(1,groupKeys);baseRow.Model=nm;baseRow.Baseline=string(base);baseRow.Metric=string(met);
   baseRow.RPaired=n;baseRow.MeanDifference=mean(d);
   baseRow.MCSE=se;baseRow.CI95Lower=mean(d)-1.96*se;
   baseRow.CI95Upper=mean(d)+1.96*se;
   RR=[RR;baseRow]; %#ok<AGROW>
  end
 end
 end % baseline loops
end
writetable(RR,fullfile(outdir,[name '_PairedMCIntervals.csv']));

% Explicit completion audit. This must show R=500 in every final setting.
[~,mode]=fileparts(outdir);
 expect=sim1_settings(mode);ref='ExactCanonicalPTS';
 grp={'DGP','LinkDesign','Alpha','Lambda'};
Q=T(T.Model==ref,:);
[gg,~]=findgroups(Q(:,grp));
C=table();
for j=1:max(gg)
 I=find(gg==j);
 row=Q(I(1),grp);
 row.Completed=height(Q(I,:));row.Expected=expect.R;
 row.Complete=row.Completed==row.Expected;
 C=[C;row]; %#ok<AGROW>
end
writetable(C,fullfile(outdir,[name '_Completion.csv']));
if any(~C.Complete)
 warning('%s has incomplete configurations; DO NOT report incomplete groups as R=%d.',name,expect.R);
end

disp(A);
end
