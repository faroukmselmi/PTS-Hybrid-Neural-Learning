function [R,agg]=run_michigan_two_neural_addon(mode)
% Reconstructed add-on: only two new fits per partition. Never overwrite archives.
if nargin<1,mode='quick';end
mode=lower(char(mode));assert(ismember(mode,{'quick','final'}),'Use quick or final');
root=fileparts(fileparts(mfilename('fullpath')));
o=michigan_joint_settings(mode);
[T,~]=michigan_load(fullfile(root,'data','Exercise_3.1_Michigan_Rural_Two-Lane_Highways_Dataset-2.xlsx'),o);
if isfinite(o.maxRows)&&height(T)>o.maxRows
 rng(o.seed,'twister');T=T(randperm(height(T),o.maxRows),:);
end
folder=fullfile(root,'generated',['two_neural_' mode]);
if ~isfolder(folder),mkdir(folder);end
shapes=readtable(fullfile(root,'results','results_michigan_extended_final','Michigan_SelectedShapes.csv'));
R=table();
for rep=1:o.splits
 opts=o;opts.seed=o.seed+100*rep;
 [ia,iv,it]=michigan_split(height(T),opts.seed);
 [A,B,C,~]=michigan_design(T,{'Length','AADT'},ia,iv,it);
 if strcmp(mode,'final')
  sh=shapes(shapes.Split==rep,:);assert(height(sh)==1);
  a=sh.Alpha;l=sh.Lambda;k=sh.NB2Size;
  P=readtable(fullfile(root,'results',sprintf('Michigan_final_Split%d_NB2GLM_Predictions.csv',rep)));
  assert(isequal(P.SourceRow,it(:))&&isequal(P.Observed,C.y),'Archived test rows differ');
  assert(max(abs(P.BaselineVariance-P.PredictedMean-P.PredictedMean.^2/k))<1e-7,'Archived NB2 size differs');
 else
  [sh,~]=michigan_systematic_shape(A,B,opts,rep,folder);
  a=sh.alpha;l=sh.lambda;
  p=michigan_pts_poisson_glm(A.X,A.y);nb=michigan_nb2_fit(A.X,A.y,p);k=nb.k;
 end
 assert(isfinite(k)&&k>0);
 nn=michigan_nb2_nn_train(A,B,k,opts);
 [z,vf,base]=michigan_pure_pts_nn_train(A,B,a,l,opts);
 for j=1:2
  if j==1
   label="NB2Neural";[mu,v,lp,zero]=michigan_nb2_nn_predict(nn,C.X,C.y);
   vc=v;ep=nn.epoch;vep=NaN;aa=NaN;ll=NaN;kk=k;
  else
   label="PurePTSNeural";
   [eta,mu,v]=pts_hybrid_predict(z.net,z.beta,C.X,a,l,base.etaCap);
   [K,~,~]=pts_canonical(eta,a,l);
   lp=pts_baseline_logpmf_fast(C.y,a,l)+C.y.*eta-K;
   zero=exp(pts_baseline_logpmf_fast(zeros(size(mu)),a,l)-K);
   vc=pts_var_predict(vf.net,C.X,mu,v,vf.bound);
   ep=z.epoch;vep=vf.epoch;aa=a;ll=l;kk=NaN;
  end
  assert(all(isfinite(mu)&mu>0&isfinite(v)&v>0&isfinite(vc)&vc>0&isfinite(lp)&isfinite(zero)&zero>=0&zero<=1+1e-10),'Invalid predictions');
  err=C.y-mu;mae=mean(abs(err));dss=mean(log(vc)+err.^2./vc);nls=-mean(lp);
  row=table(rep,label,aa,ll,kk,mae,dss,nls,ep,vep, ...
   'VariableNames',{'Split','Model','Alpha','Lambda','NB2Size','MAE','DSS_Corrected','NegativeLogScore','MeanEpoch','VarianceEpoch'});
  R=[R;row]; %#ok<AGROW>
  pred=table(it(:),C.y,mu,v,vc,zero,'VariableNames',{'SourceRow','Observed','PredictedMean','BaselineVariance','CorrectedVariance','PredictedZeroProbability'});
  writetable(pred,fullfile(folder,sprintf('Split%02d_%s_Predictions.csv',rep,char(label))));
  fprintf('Split %d %s MAE %.6f DSS %.6f NLS %.6f\n',rep,char(label),mae,dss,nls);
 end
 writetable(R,fullfile(folder,'TwoNeural_Progress.csv'));
end
agg=table();
for name=["NB2Neural","PurePTSNeural"]
 S=R(R.Model==name,:);
 agg=[agg;table(name,height(S),mean(S.MAE),mean(S.DSS_Corrected),mean(S.NegativeLogScore),'VariableNames',{'Model','Splits','MeanMAE','MeanDSS','MeanNegativeLogScore'})]; %#ok<AGROW>
end
writetable(R,fullfile(folder,'TwoNeural_Summary.csv'));writetable(agg,fullfile(folder,'TwoNeural_Aggregate.csv'));
disp(agg);
end
