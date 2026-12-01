function R=run_sales_reviewer(mode,setting)
% ASOC reviewer-revised Sales benchmark.
% Evaluation: test sample never enters shape search, early stopping,
% or preprocessing. Shape selected with validation PTS log-score.
if nargin<1,mode='quick';end
if nargin<2,setting='order_time';end
o=sales_joint_settings(mode);o.predictionSetting=setting;
o.maxCategories=[20 30 20 4 6]; % Product, Store, Team, Channel, Warehouse
% Tradeoff: rare category IDs pooled as OTHER; documented in manifest.
[T,dataMeta]=sales_review_load('US_Regional_Sales_Data.csv',o); %#ok<NASGU>
if isfinite(o.maxRows)&&height(T)>o.maxRows
 rng(o.seed,'twister');T=T(randperm(height(T),o.maxRows),:);
end
folder=fullfile(pwd,sprintf('results_sales_reviewer_%s_%s',setting,mode));
if ~exist(folder,'dir'),mkdir(folder);end
all=table();shapes=table();
for rep=1:o.splits
 opts=o;opts.seed=o.seed+100*rep;
 [ia,iv,it]=sales_split(height(T),opts.seed);
 [A,B,C,pre]=sales_review_design(T,ia,iv,it,opts);
 fprintf('\nSales (%s) split %d, %d features\n',setting,rep,pre.p);
 if rep==1
  fid=fopen(fullfile(folder,'Preprocessing_Manifest.txt'),'w');
  fprintf(fid,'Prediction setting: %s\n',setting);
  fprintf(fid,'ALL predictor transformations use training rows only.\n');
  fprintf(fid,'Top K labels are training-frequency-selected; rare/unseen categories -> OTHER.\n');
  fprintf(fid,'Categorical one-hot columns have no assumed ordinality.\n');
  fprintf(fid,'%s\n',pre.columns{:});
  fprintf(fid,'%s\n',pre.categoricalCoarsening{:});
  fclose(fid);
 end
 selected=sales_systematic_shape(A,B,opts,rep,folder);
 f=selected.fit;a=selected.alpha;l=selected.lambda;
 poisson=sales_pts_poisson_glm(A.X,A.y);
 nb=sales_nb2_fit(A.X,A.y,poisson);
 pn=sales_poisson_nn_train(A,B,poisson,opts);
 opts.alternate=false;frozen=pts_hybrid_train_alternating(A,B,f,a,l,opts);
 opts.alternate=true;alternating=pts_hybrid_train_alternating(A,B,f,a,l,opts);
 names={'InterceptOnlyPoisson','PoissonGLM','NB2GLM', ...
        'PoissonNeural','CanonicalPTSGLM','FrozenBetaHybrid','AlternatingHybrid'};
 for j=1:numel(names)
  label=names{j};ep=NaN;
  switch j
   case 1
    mu=mean(A.y)*ones(numel(C.y),1);v=mu;
    nll=mean(mu-C.y.*log(max(mu,realmin))+gammaln(C.y+1));
   case 2
    mu=exp(max(-20,min(15,C.X*poisson)));v=mu;
    nll=mean(mu-C.y.*log(max(mu,realmin))+gammaln(C.y+1));
   case 3
    [mu,v,lp]=sales_nb2_predict(nb,C.X,C.y);nll=-mean(lp);
   case 4
    mu=sales_poisson_nn_predict(pn.net,pn.beta,C.X);v=mu;
    nll=mean(mu-C.y.*log(max(mu,realmin))+gammaln(C.y+1));ep=pn.epoch;
   case 5
    eta=C.X*f.beta;
    [~,mu,v]=pts_canonical(eta,a,l);
    nll=-mean(pts_pgf_logpmf(C.y,eta,a,l));
   otherwise
    if j==6,z=frozen;else,z=alternating;end
    [eta,mu,v]=pts_hybrid_predict(z.net,z.beta,C.X,a,l,f.etaCap);
    nll=-mean(pts_pgf_logpmf(C.y,eta,a,l));ep=z.epoch;
  end
  v=max(v,1e-9);
  % Distributional zero calibration: only the base count models supply
  % valid zero probabilities; the corrected variance has no full PMF.
  if j==3
   zeroProb=(nb.k./(nb.k+mu)).^nb.k;
  elseif j>=5
   zeroProb=exp(pts_pgf_logpmf(zeros(size(mu)),eta,a,l));
  else
   zeroProb=exp(-mu);
  end
  corrected=v;vep=NaN;
  if j>=5
   if j==5
    [~,ma,va]=pts_canonical(A.X*f.beta,a,l);
    [~,mb,vb]=pts_canonical(B.X*f.beta,a,l);
   else
    [~,ma,va]=pts_hybrid_predict(z.net,z.beta,A.X,a,l,f.etaCap);
    [~,mb,vb]=pts_hybrid_predict(z.net,z.beta,B.X,a,l,f.etaCap);
   end
   vf=pts_var_train(A,B,struct('m',ma,'v',va),struct('m',mb,'v',vb),a,l,opts);
   corrected=pts_var_predict(vf.net,C.X,mu,v,vf.bound);vep=vf.epoch;
  end
  mae=mean(abs(mu-C.y));
  dss=mean(log(max(corrected,1e-9))+(C.y-mu).^2./max(corrected,1e-9));
  dispersion=mean((C.y-mu).^2./max(corrected,1e-9));
  row=table(rep,string(setting),string(label),a,l,mae,dss,nll,dispersion, ...
     ep,vep,mean(C.y),max(mu), ...
   'VariableNames',{'Split','Setting','Model','Alpha','Lambda','MAE', ...
   'DSS','NegativeLogScore','PearsonDispersion','MeanEpoch','VarianceEpoch', ...
   'TestMeanObserved','MaxPredictedMean'});
  if j<=4,row.Alpha=NaN;row.Lambda=NaN;end
  all=[all;row]; %#ok<AGROW>
  P=table(C.index(:),C.y,mu,corrected,zeroProb, ...
   'VariableNames',{'SourceRow','Observed','PredictedMean', ...
                    'PredictedVariance','PredictedZeroProbability'});
  writetable(P,fullfile(folder,sprintf('Split%02d_%s_Predictions.csv',rep,label)));
  sales_reviewer_calibration(P,rep,label,folder);
  fprintf('%-22s MAE %.5f DSS %.5f logscore %.5f\n', ...
    label,mae,dss,nll);
 end
 shapes=[shapes;table(rep,a,l,selected.score,'VariableNames', ...
                 {'Split','Alpha','Lambda','ValidationPTSLogScore'})]; %#ok<AGROW>
 writetable(all,fullfile(folder,'Sales_Summary_Progress.csv'));
 writetable(shapes,fullfile(folder,'Sales_Shapes_Progress.csv'));
end
writetable(all,fullfile(folder,'Sales_Summary.csv'));
writetable(shapes,fullfile(folder,'Sales_SelectedShapes.csv'));
agg=sales_reviewer_aggregate(all);
writetable(agg,fullfile(folder,'Sales_Aggregate.csv'));
paired=sales_reviewer_paired(all);
writetable(paired,fullfile(folder,'Sales_PairedDifferences.csv'));
R=all;disp(agg);
end
