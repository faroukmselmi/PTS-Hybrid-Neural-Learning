function R=run_michigan_joint(mode,filename)
if nargin<1,mode='quick';end
if nargin<2||isempty(filename)
 filename=fullfile(fileparts(fileparts(mfilename('fullpath'))),'data','Exercise_3.1_Michigan_Rural_Two-Lane_Highways_Dataset-2.xlsx');
end
o=michigan_joint_settings(mode);
[T,~]=michigan_load(filename,o);
assert(all(ismember({'Length','AADT','Crashes'},T.Properties.VariableNames)), ...
 'Workbook must contain Crashes, Length and AADT');
if isfinite(o.maxRows)&&height(T)>o.maxRows
 rng(o.seed,'twister');T=T(randperm(height(T),o.maxRows),:);
end
allResults=table();allShapes=table();allFailures=table();
for rep=1:o.splits
 opts=o;opts.seed=o.seed+100*rep; % no cumulative mutation across splits
 [ia,iv,it]=michigan_split(height(T),opts.seed);
 [A,B,C,~]=michigan_design(T,{'Length','AADT'},ia,iv,it);
 fprintf('\nMichigan %s split %d: train %d valid %d test %d\n', ...
  mode,rep,numel(A.y),numel(B.y),numel(C.y));
 % Systematic prespecified coarse-to-fine regression-compatible selection.
 outdir=fullfile(pwd,['results_michigan_extended_' lower(mode)]);
 if ~exist(outdir,'dir'),mkdir(outdir);end
 [chosen,audit]=michigan_systematic_shape(A,B,opts,rep,outdir); %#ok<NASGU>
 f=chosen.fit;a=chosen.alpha;l=chosen.lambda;best=chosen.score;
 % Explicitly enforce domain on all rows without using held-out y.
 % The design is clipped by its training preprocessing and slope box bound.
 assert(all(B.X*f.beta<f.etaCap)&&all(C.X*f.beta<f.etaCap), ...
  'Domain check failed: feature limits may not match training support');
 poisson=michigan_pts_poisson_glm(A.X,A.y);
 nb=michigan_nb2_fit(A.X,A.y,poisson);
 opts.alternate=false;frozen=pts_hybrid_train_alternating(A,B,f,a,l,opts);
 opts.alternate=true;alternating=pts_hybrid_train_alternating(A,B,f,a,l,opts);
 modelNames={'PoissonGLM','NB2GLM','CanonicalPTSGLM', ...
  'FrozenBetaHybrid','AlternatingHybrid'};
 for j=1:numel(modelNames)
  name=modelNames{j};meanEpoch=NaN;varEpoch=NaN;etaC=[];
  if j==1
   mA=exp(max(-25,min(18,A.X*poisson)));
   mB=exp(max(-25,min(18,B.X*poisson)));
   mC=exp(max(-25,min(18,C.X*poisson)));
   vA=mA;vB=mB;vC=mC;vc=vC;
   score=mean(mC-C.y.*log(max(mC,realmin))+gammaln(C.y+1));
  elseif j==2
   [mA,vA]=michigan_nb2_predict(nb,A.X);
   [mB,vB]=michigan_nb2_predict(nb,B.X);
   [mC,vC,lp]=michigan_nb2_predict(nb,C.X,C.y);
   vc=vC;score=-mean(lp);
  elseif j==3
   [~,mA,vA]=pts_canonical(A.X*f.beta,a,l);
   [~,mB,vB]=pts_canonical(B.X*f.beta,a,l);
   [~,mC,vC]=pts_canonical(C.X*f.beta,a,l);
   etaC=C.X*f.beta;score=pts_validation_logscore_fast(C.y,etaC,a,l);
  else
   if j==4,z=frozen;else,z=alternating;end
   [~,mA,vA]=pts_hybrid_predict(z.net,z.beta,A.X,a,l,f.etaCap);
   [~,mB,vB]=pts_hybrid_predict(z.net,z.beta,B.X,a,l,f.etaCap);
   [etaC,mC,vC]=pts_hybrid_predict(z.net,z.beta,C.X,a,l,f.etaCap);
   meanEpoch=z.epoch;score=pts_validation_logscore_fast(C.y,etaC,a,l);
  end
  if j>=3
   varfit=pts_var_train(A,B,struct('m',mA,'v',vA), ...
                 struct('m',mB,'v',vB),a,l,opts);
   vc=pts_var_predict(varfit.net,C.X,mC,vC,varfit.bound);
   varEpoch=varfit.epoch;
   H=array2table(varfit.history,'VariableNames', ...
       {'Bound','Epoch','ValidationDSS'});
   writetable(H,sprintf('Michigan_%s_Split%d_%s_VarianceHistory.csv', ...
      mode,rep,name));
  end
  mae=mean(abs(C.y-mC));
  dss=mean(log(max(vC,1e-12))+(C.y-mC).^2./max(vC,1e-12));
  cdss=mean(log(max(vc,1e-12))+(C.y-mC).^2./max(vc,1e-12));
  disp0=mean((C.y-mC).^2./max(vc,1e-12));
  fprintf('%-19s MAE %.4f DSS %.4f -> %.4f LogScore %.4f max(m) %.2f\n', ...
    name,mae,dss,cdss,score,max(mC));
  row=table(rep,string(name),a,l,mae,dss,cdss,disp0,score, ...
       meanEpoch,varEpoch,max(mC),prctile(mC,99), ...
       'VariableNames',{'Split','Model','Alpha','Lambda', ...
       'MAE','DSS_PTS','DSS_Corrected','PearsonDispersion', ...
       'NegativeLogScore','MeanEpoch','VarianceEpoch','MaxPredictedMean', ...
       'P99PredictedMean'});
  if j<=2,row.Alpha=NaN;row.Lambda=NaN;end
  allResults=[allResults;row]; %#ok<AGROW>
  % Store paired row identifiers to enable same-row comparisons.
  pred=table(it(:),C.y,mC,vC,vc,abs(C.y-mC), ...
   'VariableNames',{'SourceRow','Observed','PredictedMean', ...
   'BaselineVariance','CorrectedVariance','AbsoluteError'});
  writetable(pred,sprintf('Michigan_%s_Split%d_%s_Predictions.csv',mode,rep,name));
  if j==3
   shapeRow=table(rep,a,l,best,f.meanCap,f.slopeShrink, ...
     mean(A.y),var(A.y),mean(A.y==0),max(A.y),nb.k,nb.exitflag, ...
     'VariableNames',{'Split','Alpha','Lambda','ValidationPTSLogScore', ...
       'TrainingMeanCap','PTSSlopeShrinkFactor','TrainingMean', ...
       'TrainingVariance','TrainingZeroFraction','TrainingMax', ...
       'NB2Size','NB2ExitFlag'});
   allShapes=[allShapes;shapeRow]; %#ok<AGROW>
  end
 end
 % Split checkpoint: summary is written before starting the next split.
 writetable(allResults,fullfile(outdir,'Michigan_Summary_Progress.csv'));
 writetable(allShapes,fullfile(outdir,'Michigan_Shape_Progress.csv'));
end
prefix=['MichiganExtended_' lower(mode)];
writetable(allResults,[prefix '_Summary.csv']);
writetable(allShapes,[prefix '_ShapeCandidates.csv']);
R=allResults;Aggregate=michigan_experiment_aggregate(allResults,prefix);
disp(Aggregate);
 writetable(Aggregate,fullfile(outdir,'Michigan_Aggregate.csv'));
 writetable(allResults,fullfile(outdir,'Michigan_Summary.csv'));
 writetable(allShapes,fullfile(outdir,'Michigan_SelectedShapes.csv'));
end
