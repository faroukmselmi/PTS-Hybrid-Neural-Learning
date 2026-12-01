function [R,agg]=run_sales_two_neural_addon(mode,setting)
% Fit ONLY the two new neural benchmarks; final (20 splits) by default.
% Run from the directory containing this file and the original data/results.
if nargin<1,mode='final';end
if nargin<2,setting='order_time';end
mode=char(mode);setting=char(setting);
o=sales_joint_settings(mode);o.predictionSetting=setting;
o.maxCategories=[20 30 20 4 6];
old=fullfile(pwd,sprintf('results_sales_reviewer_%s_%s',setting,mode));
folder=fullfile(pwd,sprintf('results_sales_two_neural_%s_%s',setting,mode));
if strcmpi(mode,'final')
 old=fullfile(fileparts(fileparts(mfilename('fullpath'))),'results');
end
previous=readtable(fullfile(old,'Sales_Summary.csv'),'TextType','string');
shapes=readtable(fullfile(old,'Sales_SelectedShapes.csv'));
expected=["InterceptOnlyPoisson","PoissonGLM","NB2GLM","PoissonNeural", ...
 "CanonicalPTSGLM","FrozenBetaHybrid","AlternatingHybrid"];
assert(height(previous)==7*o.splits && all(previous.Setting==string(setting)), ...
 'Old summary does not match requested protocol');
assert(height(shapes)==o.splits,'Missing selected shapes');
[T,~]=sales_review_load('US_Regional_Sales_Data.csv',o);
if isfinite(o.maxRows)&&height(T)>o.maxRows
 rng(o.seed,'twister');T=T(randperm(height(T),o.maxRows),:);
end
if ~exist(folder,'dir'),mkdir(folder);end
R=previous([],:);audit=table();
for rep=1:o.splits
 opts=o;opts.seed=o.seed+100*rep;
 [ia,iv,it]=sales_split(height(T),opts.seed);
 [A,B,C,~]=sales_review_design(T,ia,iv,it,opts);
 oldRows=previous(previous.Split==rep,:);
 assert(height(oldRows)==7 && all(ismember(expected,oldRows.Model)), ...
  'Old model rows missing or duplicated in split %d',rep);
 for j=1:numel(expected)
  P=readtable(fullfile(old,sprintf('Split%02d_%s_Predictions.csv',rep,char(expected(j)))));
  assert(isequal(P.SourceRow(:),C.index(:))&&isequal(P.Observed(:),C.y(:)), ...
   'Test rows or responses differ in split %d model %s',rep,char(expected(j)));
 end
 s=shapes(shapes.Split==rep,:);assert(height(s)==1,'Invalid saved shape');
 a=s.Alpha;l=s.Lambda;
 p=sales_pts_poisson_glm(A.X,A.y);nb=sales_nb2_fit(A.X,A.y,p);
 [m0,v0]=sales_nb2_predict(nb,C.X,C.y);
 P=readtable(fullfile(old,sprintf('Split%02d_NB2GLM_Predictions.csv',rep)));
 assert(max(abs(m0-P.PredictedMean))<1e-5 && max(abs(v0-P.PredictedVariance))<1e-4, ...
  'Reconstructed NB2 baseline differs from saved predictions in split %d',rep);
 nn=sales_nb2_nn_train(A,B,nb.k,opts);
 [z,vf,base]=sales_pure_pts_nn_train(A,B,a,l,opts);
 for j=1:2
  if j==1
   label="NB2Neural";[mu,v,lp,zeroProb]=sales_nb2_nn_predict(nn,C.X,C.y);
   corrected=v;aa=NaN;ll=NaN;ep=nn.epoch;vep=NaN;k=nb.k;
  else
   label="PurePTSNeural";
   [eta,mu,v]=pts_hybrid_predict(z.net,z.beta,C.X,a,l,base.etaCap);
   lp=pts_pgf_logpmf(C.y,eta,a,l);
   zeroProb=exp(pts_pgf_logpmf(zeros(size(mu)),eta,a,l));
   corrected=pts_var_predict(vf.net,C.X,mu,v,vf.bound);
   aa=a;ll=l;ep=z.epoch;vep=vf.epoch;k=NaN;
  end
  assert(all(isfinite(mu)&mu>0&isfinite(v)&v>0&isfinite(corrected)&corrected>0) ...
   && all(isfinite(lp)) && all(isfinite(zeroProb)&zeroProb>=0&zeroProb<=1), ...
   'Invalid predictions in split %d',rep);
  res=(C.y-mu).^2;mae=mean(abs(C.y-mu));
  dss=mean(log(max(corrected,1e-9))+res./max(corrected,1e-9));
  rawDSS=mean(log(max(v,1e-9))+res./max(v,1e-9));
  nll=-mean(lp);dispersion=mean(res./max(corrected,1e-9));
  row=table(rep,string(setting),label,aa,ll,mae,dss,nll,dispersion, ...
   ep,vep,mean(C.y),max(mu),'VariableNames',previous.Properties.VariableNames);
  R=[R;row]; %#ok<AGROW>
  audit=[audit;table(rep,label,k,aa,ll,rawDSS,dss,mean(zeroProb),mean(mu), ...
   mean(C.y==0),ep,vep,'VariableNames',{'Split','Model','NB2Size','Alpha','Lambda', ...
   'DSS_Reference','DSS_Corrected','PredictedZeroFraction','MeanPredictedCount', ...
   'ObservedZeroFraction','MeanEpoch','VarianceEpoch'})]; %#ok<AGROW>
  P=table(C.index(:),C.y,mu,corrected,zeroProb,'VariableNames', ...
   {'SourceRow','Observed','PredictedMean','PredictedVariance','PredictedZeroProbability'});
  writetable(P,fullfile(folder,sprintf('Split%02d_%s_Predictions.csv',rep,char(label))));
  sales_reviewer_calibration(P,rep,char(label),folder);
  fprintf('Split %2d %-16s MAE %.5f DSS %.5f NLS %.5f\n', ...
   rep,char(label),mae,dss,nll);
 end
 writetable(R,fullfile(folder,'Sales_TwoNeural_Progress.csv'));
 writetable(audit,fullfile(folder,'Sales_TwoNeural_Diagnostics.csv'));
end
% Keep the original folder unchanged. Copy its per-split prediction files
% to enable the existing calibration runner on all nine models.
for rep=1:o.splits
 for j=1:numel(expected)
  for suffix={'Predictions','Calibration'}
   file=sprintf('Split%02d_%s_%s.csv',rep,char(expected(j)),suffix{1});
   copyfile(fullfile(old,file),fullfile(folder,file));
  end
 end
end
combined=[previous;R];combined=sortrows(combined,'Split');
assert(height(combined)==9*o.splits,'Incomplete nine-model comparison');
writetable(R,fullfile(folder,'Sales_TwoNeural_Summary.csv'));
writetable(sales_reviewer_aggregate(R),fullfile(folder,'Sales_TwoNeural_Aggregate.csv'));
writetable(combined,fullfile(folder,'Sales_Summary.csv'));
agg=sales_reviewer_aggregate(combined);
writetable(agg,fullfile(folder,'Sales_Aggregate.csv'));
writetable(sales_reviewer_paired(combined),fullfile(folder,'Sales_PairedDifferences.csv'));
copyfile(fullfile(old,'Sales_SelectedShapes.csv'),fullfile(folder,'Sales_SelectedShapes.csv'));
copyfile(fullfile(old,'Preprocessing_Manifest.txt'),fullfile(folder,'Preprocessing_Manifest.txt'));
disp(agg);
end
