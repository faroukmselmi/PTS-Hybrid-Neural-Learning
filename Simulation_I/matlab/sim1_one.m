function T=sim1_one(o,a,l,dgp,r)
% Simulation I: canonical PTS and correctly specified noncanonical PTS
% log-linear conditional-mean experiments. Shapes are known oracle values.
seed=o.seed+100000*find(strcmp(o.dgps,dgp),1)+r*47+round(100*a)+round(10*l);
rng(seed,'twister');n=o.nTrain+o.nTest;
Z=-.25+.5*rand(n,4);X=[ones(n,1),Z];
trueBeta=[-1;-.5;.3;.8;1.3];
if any(strcmpi(dgp,{'PTS_LOG','NB2_PTSVAR_LOG'}))
 % Correctly specified PTS-type moments under noncanonical log mean:
 % E(Y|X)=exp(X*beta0), natural eta=psi_{a,l}(E(Y|X)).
 % PTS_LOG uses full PTS; NB2_PTSVAR_LOG uses a different count law
 % with exactly the same conditional mean and variance.
 linkDesign='LogMean';truthMean=exp(X*trueBeta);
 eta=pts_eta_for_mean(truthMean,a,l);
 [~,~,truthVarPTS]=pts_canonical(eta,a,l);
else
 linkDesign='Canonical';eta=X*trueBeta;
 [~,truthMean,truthVarPTS]=pts_canonical(eta,a,l);
end
switch upper(dgp)
 case {'PTS','PTS_LOG'},y=sim2_pts_sample(eta,a,l);vTrue=truthVarPTS;
 case 'NB2_PTSVAR_LOG'
  % NON-PTS count law, exact PTS-type first and second conditional moments.
  % Heterogeneous NB2 size k_i=m_i^2/(V_PTS(m_i)-m_i).
  ki=truthMean.^2./max(truthVarPTS-truthMean,1e-10);
  yy=truthMean.*(randg(ki)./ki);
  y=sim2_poisson_sample(yy);vTrue=truthVarPTS;
 case 'POISSON',y=sim2_poisson_sample(truthMean);vTrue=truthMean;
 case 'NB2',k=o.nbK;u=randg(k*ones(n,1))/k;
  y=sim2_poisson_sample(truthMean.*u);vTrue=truthMean+truthMean.^2/k;
end
tr=1:o.nTrain;te=o.nTrain+1:n;
fit=pts_glm_fit(X(tr,:),y(tr),a,l);
% Euler inverse grid built from the PRESPECIFIED DGP covariate support,
% never from observed responses or held-out test outcomes.
if any(strcmpi(dgp,{'PTS_LOG','NB2_PTSVAR_LOG'}))
 spread=sum(abs(trueBeta(2:end)))*.25;
 edgeM=exp([trueBeta(1)-spread;trueBeta(1)+spread]);
else
 % Canonical truth eta theoretical range [-1.725,-.275].
 [~,edgeM]=pts_canonical([-1.725;-.275],a,l);
end
mLow=min(edgeM)/o.eulerRangeExpansion;
mHigh=max(edgeM)*o.eulerRangeExpansion;
try
 [E,eulerErr]=sim1_cached_euler(a,l,mLow,mHigh,o.eulerGridN);
 start=zeros(size(fit.beta));
 start(1)=pts_eta_for_mean(max(mean(y(tr)),1e-6),a,l);
 fe=sim1_euler_fit(X(tr,:),y(tr),a,l,E,start);
 euStatus=1;
catch ME
 fe=struct('beta',nan(size(fit.beta)),'iterations',NaN,'meanErrAtFit',NaN);
 eulerErr=NaN;euStatus=0;
 warning('Euler failure a=%g lambda=%g rep=%d: %s',a,l,r,ME.message);
end
q=sim1_pts_type_fit(X(tr,:),y(tr),a,l);
be=sim2_poisson_fit(X(tr,:),y(tr));nb=sim2_nb2_fit(X(tr,:),y(tr),be);
models={'ExactCanonicalPTS';'EulerCanonicalPTS';'PTSTypeLogLinkQL';'PoissonGLM';'NB2GLM'};
betas={fit.beta;fe.beta;q.beta;be;nb.beta};
rows=cell(5,1);
for k=1:5
 name=models{k}; b=betas{k};
 if any(~isfinite(b))
  rows{k}=one(name,nan(numel(te),1),nan(numel(te),1),NaN,b);
  continue;
 end
 if k==1
  ep=X(te,:)*b;
  if any(ep>=log1p(1/l)),rows{k}=one(name,nan(numel(te),1),nan(numel(te),1),NaN,b);continue;end
  [~,mu,v]=pts_canonical(ep,a,l);
 elseif k==2
  % IMPORTANT: evaluate Euler predictions on the Euler model itself,
  % not using K'(X*b).  The old implementation inadvertently did that.
  ep=X(te,:)*b;
  [mu,v]=sim1_euler_predict(ep,E);
 elseif k==3
  mu=exp(max(-25,min(18,X(te,:)*b)));
  ep=pts_eta_for_mean(mu,a,l);[~,~,v]=pts_canonical(ep,a,l);
 elseif k==4
  mu=exp(max(-25,min(18,X(te,:)*b)));v=mu;
 else
  [mu,v]=sim2_nb2_predict(nb,X(te,:),y(te));
 end
 if k==2,errEuler=eulerErr;else,errEuler=NaN;end
 rows{k}=one(name,mu,v,errEuler,b);
end
T=vertcat(rows{:});
function z=coeffErr(b,name)
 if strcmp(name,'ExactCanonicalPTS') || strcmp(name,'EulerCanonicalPTS')
  if any(strcmpi(dgp,{'PTS_LOG','NB2_PTSVAR_LOG'})),z=NaN;else,z=norm(b-trueBeta);end
 else
  if any(strcmpi(dgp,{'PTS_LOG','NB2_PTSVAR_LOG'})) && strcmp(name,'PTSTypeLogLinkQL')
   z=norm(b-trueBeta);
  else
   z=NaN; % Coefficients have a different link / target.
  end
 end
end
function t=one(name,mu,v,err,b)
 if all(isfinite(mu))&&all(isfinite(v))
  maeTrue=mean(abs(mu-truthMean(te)));
  maeY=mean(abs(mu-y(te)));
  dss=mean(log(v)+(y(te)-mu).^2./v);
  ratio=mean((y(te)-mu).^2./v);
  switch name
   case {'ExactCanonicalPTS','EulerCanonicalPTS','PTSTypeLogLinkQL'}
    e=pts_eta_for_mean(mu,a,l);
    zeropred=mean(pts_baseline_prob0(e,a,l));
    lp=pts_pgf_logpmf(y(te),e,a,l);
    [cov,missing]=sim_count_coverage90(y(te),mu,'PTS',a,l);
    tail5=mean(sim_count_tail_probability(mu,'PTS',a,l,5));
    tail10=mean(sim_count_tail_probability(mu,'PTS',a,l,10));
   case 'PoissonGLM'
    zeropred=mean(exp(-mu));
    lp=y(te).*log(max(mu,1e-12))-mu-gammaln(y(te)+1);
    [cov,missing]=sim_count_coverage90(y(te),mu,'POISSON',NaN,NaN);
    tail5=mean(sim_count_tail_probability(mu,'POISSON',NaN,NaN,5));
    tail10=mean(sim_count_tail_probability(mu,'POISSON',NaN,NaN,10));
   case 'NB2GLM'
    zeropred=mean((nb.k./(nb.k+mu)).^nb.k);
    lp=gammaln(y(te)+nb.k)-gammaln(nb.k)-gammaln(y(te)+1) ...
       +nb.k.*log(nb.k./(nb.k+mu))+y(te).*log(mu./(nb.k+mu));
    [cov,missing]=sim_count_coverage90(y(te),mu,'NB2',nb.k,NaN);
    tail5=mean(sim_count_tail_probability(mu,'NB2',nb.k,NaN,5));
    tail10=mean(sim_count_tail_probability(mu,'NB2',nb.k,NaN,10));
  end
  nls=mean(-lp);
  refCover=mean(cov,'omitnan');
  [~,idx]=sort(mu);five=nan(1,5);
  for jj=1:5
   z=idx(floor((jj-1)*numel(idx)/5)+1:floor(jj*numel(idx)/5));
   five(jj)=sum((y(te(z))-mu(z)).^2)/sum(v(z));
  end
 else
  maeTrue=NaN;maeY=NaN;dss=NaN;ratio=NaN;zeropred=NaN;
  nls=NaN;refCover=NaN;missing=NaN;five=nan(1,5);
  tail5=NaN;tail10=NaN;
 end
 if strcmp(name,'NB2GLM'),nbk=nb.k;nbExit=nb.exitflag;else,nbk=NaN;nbExit=NaN;end
 t=table(string(dgp),string(linkDesign),a,l,r,string(name),maeTrue,maeY,nbk,nbExit,...
  dss,ratio,mean(vTrue(te)./truthMean(te)),mean(truthMean(te)),...
  mean(vTrue(te)),mean(y(te)==0),zeropred,coeffErr(b,name),...
  err,euStatus,nls,refCover,missing,...
  mean(y(te)>=5),mean(y(te)>=10),tail5,tail10,five(1),five(2),five(3),five(4),five(5),...
  'VariableNames',{'DGP','LinkDesign','Alpha','Lambda','Replication','Model',...
  'MAE_TrueMean','MAE_Y','NBkEstimate','NBExitflag','DSS','Pearson','TrueDispersion',...
  'TrueMean','TrueVar','ObservedZero','PredictedZero','BetaErrorNorm',...
  'EulerMaxPsiError','EulerSuccess','NLS','RefCoverage90','CoverageMissing',...
  'ObservedTail5','ObservedTail10','PredictedTail5','PredictedTail10','VarianceRatioQ1','VarianceRatioQ2',...
  'VarianceRatioQ3','VarianceRatioQ4','VarianceRatioQ5'});
end
end
