function R=run_michigan_poisson_addon(mode,filename)
% Adds intercept-only Poisson and independent Poisson NN to the 20-split
% extended-grid Michigan results. Existing five-model results are NEVER rerun.
% Modes: quick (single reduced-row smoke test), pilot (three FULL-data
% split seeds with reduced epochs), final (20 FULL-data split seeds).
if nargin<1||isempty(mode),mode='quick';end
if nargin<2||isempty(filename)
 filename=fullfile(fileparts(fileparts(mfilename('fullpath'))),'data','Exercise_3.1_Michigan_Rural_Two-Lane_Highways_Dataset-2.xlsx');
end
o=michigan_joint_settings('final');
mode=lower(char(mode));
if strcmp(mode,'quick')
 o.splits=1;o.maxRows=3000;o.epochs=8;o.patience=4;
elseif strcmp(mode,'pilot')
 o.splits=3;o.maxRows=Inf;o.epochs=30;o.patience=8;
elseif strcmp(mode,'final')
 o.splits=20;o.maxRows=Inf;
else
 error('Mode must be quick, pilot or final');
end
% No external test selection; only the original feature design and splits.
[T,~]=michigan_load(filename,o);
assert(all(ismember({'Length','AADT','Crashes'},T.Properties.VariableNames)), ...
 'Michigan workbook must include Length, AADT, Crashes');
if isfinite(o.maxRows)&&height(T)>o.maxRows
 rng(o.seed,'twister');T=T(randperm(height(T),o.maxRows),:);
end
outdir=fullfile(pwd,['results_michigan_poisson_addon_' mode]);
if ~exist(outdir,'dir'),mkdir(outdir);end
referenceFile=fullfile(fileparts(fileparts(mfilename('fullpath'))),'results','Michigan_Previous5_Summary.csv');
if strcmp(mode,'final')
 assert(exist(referenceFile,'file')==2,'Missing original five-model summary');
 reference=readtable(referenceFile);
 assert(height(reference)==100, 'Expected exactly 100 previous results (20 x 5).');
else
 reference=table();
end
% Avoid changing the original training/prediction implementation.
allResults=table();checks=table();
for rep=1:o.splits
 opts=o;opts.seed=o.seed+100*rep;
 checkpoint=fullfile(outdir,sprintf('Split%02d_ExtraModels.csv',rep));
 if strcmp(mode,'final')&&exist(checkpoint,'file')==2
  part=readtable(checkpoint);
  if height(part)==2 && any(strcmp(string(part.Model),'PoissonIntercept')) && ...
     any(strcmp(string(part.Model),'PoissonNeural'))
   fprintf('Resuming from saved split %d\n',rep);
   allResults=[allResults;part]; %#ok<AGROW>
   continue;
  end
 end
 [ia,iv,it]=michigan_split(height(T),opts.seed);
 [A,B,C,~]=michigan_design(T,{'Length','AADT'},ia,iv,it);
 fprintf('\nMichigan add-on (%s) split %d/%d: train=%d valid=%d test=%d\n', ...
 mode,rep,o.splits,numel(A.y),numel(B.y),numel(C.y));
 % Refit the original Poisson GLM solely as a reproducibility anchor.
 base=michigan_pts_poisson_glm(A.X,A.y);
 poissonC=exp(max(-25,min(18,C.X*base)));
 baseRow=michigan_baseline_metric(rep,'PoissonGLM_check',C.y,poissonC,NaN);
 if strcmp(mode,'final')
  ix=find(reference.Split==rep & strcmp(string(reference.Model),'PoissonGLM'));
  assert(numel(ix)==1,'Exactly one Poisson reference result required per split');
  diffm=abs(baseRow.MAE-reference.MAE(ix));
  assert(diffm<1e-8, ...
   ['Original Michigan Poisson does NOT match split %d: ' ...
    'MAE gap %.8g. Stop: check workbook, row order or preprocessing.'], ...
   rep,diffm);
 end
 checks=[checks;table(rep,baseRow.MAE, ...
     'VariableNames',{'Split','PoissonReferenceMAE'})]; %#ok<AGROW>
 % Intercept-only mean is estimated on TRAIN only, no validation/test labels.
 mu0=max(mean(A.y),1e-10);
 pred0=repmat(mu0,numel(C.y),1);
 r0=michigan_baseline_metric(rep,'PoissonIntercept',C.y,pred0,NaN);
 % Independent NN: Poisson GLM fixed baseline with neural mean correction.
 nn=michigan_poisson_nn_train(A,B,base,opts);
 predNN=michigan_poisson_nn_predict(nn.net,base,C.X);
 rnn=michigan_baseline_metric(rep,'PoissonNeural',C.y,predNN,nn.epoch);
 pair=[r0;rnn];
 writetable(pair,checkpoint);
 pred=table(it(:),C.y,pred0,predNN,poissonC, ...
  'VariableNames',{'SourceRow','Observed','PoissonIntercept', ...
  'PoissonNeural','PoissonGLM'});
 writetable(pred,fullfile(outdir,sprintf('Split%02d_ExtraPredictions.csv',rep)));
 allResults=[allResults;pair]; %#ok<AGROW>
 writetable(allResults,fullfile(outdir,'Michigan_ExtraModels_Progress.csv'));
 fprintf(' Intercept: MAE %.4f | PoissonNN: MAE %.4f (epoch %d)\n', ...
 r0.MAE,rnn.MAE,nn.epoch);
end
writetable(allResults,fullfile(outdir,'Michigan_ExtraModels_Summary.csv'));
writetable(checks,fullfile(outdir,'Michigan_PairingCheck.csv'));
agg=aggregate_extras(allResults);
writetable(agg,fullfile(outdir,'Michigan_ExtraModels_Aggregate.csv'));
if strcmp(mode,'final')
 old=reference;
 % Preserve original 5 rows and add two new rows, with transparent column
 % names. Complete missing columns with NaN where the metric is undefined.
 old.MeanPredictedCount=nan(height(old),1);
 old.ObservedZeroFraction=nan(height(old),1);
 old.PredictedZeroFraction=nan(height(old),1);
 old=old(:,{'Split','Model','MAE','DSS_PTS','DSS_Corrected', ...
  'PearsonDispersion','NegativeLogScore','MeanEpoch', ...
  'MaxPredictedMean','P99PredictedMean','MeanPredictedCount', ...
  'ObservedZeroFraction','PredictedZeroFraction'});
 merged=[old;allResults];
 writetable(merged,fullfile(outdir,'Michigan_SevenModel_Summary.csv'));
 ag7=aggregate_extras(merged);
 writetable(ag7,fullfile(outdir,'Michigan_SevenModel_Aggregate.csv'));
 % Paired MAE improvements: positive => Frozen Hybrid better.
 p=table();for rep=1:20
  f=merged(merged.Split==rep & strcmp(string(merged.Model),'FrozenBetaHybrid'),:);
  x=merged(merged.Split==rep & strcmp(string(merged.Model),'PoissonNeural'),:);
  z=merged(merged.Split==rep & strcmp(string(merged.Model),'PoissonIntercept'),:);
  assert(height(f)==1&&height(x)==1&&height(z)==1);
  p=[p;table(rep,x.MAE-f.MAE, ...
      z.MAE-f.MAE, ...
      'VariableNames',{'Split','NNminusFrozen_MAE','InterceptMinusFrozen_MAE'})]; %#ok<AGROW>
 end
 writetable(p,fullfile(outdir,'Michigan_PairedDifferences.csv'));
 fprintf('\nSeven-model aggregate:\n');disp(ag7);
else
 disp(agg);
end
R=allResults;
end

function ag=aggregate_extras(rows)
models=unique(string(rows.Model),'stable');ag=table();
for j=1:numel(models)
 d=rows(strcmp(string(rows.Model),models(j)),:);
 t=table(models(j),height(d),mean(d.MAE), ...
   mean(d.DSS_Corrected),mean(d.NegativeLogScore), ...
   'VariableNames',{'Model','Splits','MeanMAE','MeanDSS','MeanNegativeLogScore'});
 ag=[ag;t]; %#ok<AGROW>
end
end
