function S=sim2_one(o,scenario,a,l,dgp,r)
% Reconstructed replication driver, not recovered original source.
% Deterministic independent streams; original per-replication seeds unknown.
s=1+strcmp(scenario,'B'); k=find(strcmpi(dgp,o.dgps),1);
j=find(abs(o.shapePairs(:,1)-a)<1e-12 & abs(o.shapePairs(:,2)-l)<1e-12,1);
seed=o.seed+1000000*s+100000*k+10000*j+r;
rng(seed,'twister');
T=sample(o.nTrain);V=sample(o.nValid);E=sample(o.nTest);
o.seed=seed+1000;
% Fit all models using identical observations.
pb=sim2_poisson_fit(T.X,T.y); nb=sim2_nb2_fit(T.X,T.y,pb);
mu=max(mean(T.y),1e-9); m=mu*ones(size(E.y));
S=row('InterceptOnlyPoisson',m,m,'Poisson',NaN,NaN,NaN,NaN,[]);
m=exp(max(-25,min(18,E.X*pb)));S=[S;row('PoissonGLM',m,m,'Poisson',NaN,NaN,NaN,NaN,[])];
[m,v]=sim2_nb2_predict(nb,E.X);S=[S;row('NB2GLM',m,v,'NB2',nb.k,NaN,NaN,NaN,[])];
% Reconstructed comparator: residual networks with fixed fitted dispersion.
for typ={'Poisson','NB2'}
 type=typ{1}; b=pb; sizeNB=NaN;
 if strcmp(type,'NB2'),b=nb.beta;sizeNB=nb.k;end
 f=sim2_log_neural(T,V,b,sizeNB,o);m=sim2_log_neural_predict(f,E.X);
 v=m;if isfinite(sizeNB),v=m+m.^2/sizeNB;end
 S=[S;row([type 'Neural'],m,v,type,sizeNB,f.epoch,NaN,NaN,[])]; %#ok<AGROW>
end
cap=min(log1p(1/l)-1e-5,pts_eta_for_mean(max([prctile(T.y,99.5),5*mean(T.y),3]),a,l));
g=pts_glm_fit(T.X,T.y,a,l);g.beta=sim2_constrain_beta(g.beta,T.X,cap);g.etaCap=cap;
eta=E.X*g.beta;[~,m,v]=pts_canonical(eta,a,l);
S=[S;row('CanonicalPTSGLM',m,v,'PTS',NaN,NaN,NaN,cap,eta)];
for name={'FrozenBetaHybrid','AlternatingHybrid','PurePTSNeural'}
 nm=name{1};b=g;opt=o;opt.alternate=strcmp(nm,'AlternatingHybrid');
 if strcmp(nm,'PurePTSNeural')
  b.beta=zeros(size(g.beta));b.beta(1)=min(cap-1e-5,pts_eta_for_mean(mu,a,l));
 end
 f=pts_hybrid_train_alternating(T,V,b,a,l,opt);
 [~,mt,vt]=pts_hybrid_predict(f.net,f.beta,T.X,a,l,cap);
 [~,mv,vv]=pts_hybrid_predict(f.net,f.beta,V.X,a,l,cap);
 [eta,m,v]=pts_hybrid_predict(f.net,f.beta,E.X,a,l,cap);
 vf=pts_var_train(T,V,struct('m',mt,'v',vt),struct('m',mv,'v',vv),a,l,opt);
 vc=pts_var_predict(vf.net,E.X,m,v,vf.bound);
 S=[S;row(nm,m,vc,'PTS',NaN,f.epoch,vf.epoch,cap,eta)]; %#ok<AGROW>
end
assert(height(S)==9 && all(isfinite(S.MAE_Y)) && all(isfinite(S.DSS)) && all(isfinite(S.NLS)));
 function D=sample(n)
  if strcmp(scenario,'A')
   z=.5*rand(n,4)-.25; X=[ones(n,1),z];
   eta=X*[-1;-.5;.3;.8;1.3]+.35*sin(pi*z(:,1))+.25*(z(:,2).^2-1/48)+.30*z(:,1).*z(:,3);
  else
   z=2*rand(n,4)-1;X=[ones(n,1),z];
   eta=-1.30+.40*sin(pi*z(:,1).*z(:,2).*(1+.75*z(:,3).^2))+.30*cos(pi*z(:,3).*z(:,4))+.25*z(:,4).^3+.20*z(:,1).^2.*z(:,4);
  end
  [~,m0,v0]=pts_canonical(eta,a,l);
  switch upper(dgp)
   case 'PTS',y=sim2_pts_sample(eta,a,l);
   case 'POISSON',y=sim2_poisson_sample(m0);v0=m0;
   case 'NB2',y=sim2_poisson_sample(randg(2*ones(n,1)).*m0/2);v0=m0+m0.^2/2;
  end
  D=struct('X',X,'y',y,'m',m0,'v',v0);
 end
 function R=row(model,m,v,type,sizeNB,ep,vep,etaCap,eta)
  y=E.y;m=m(:);v=v(:);assert(all(isfinite(m)&m>0&isfinite(v)&v>0));
  switch upper(type)
   case 'PTS'
    lp=pts_pgf_logpmf(y,eta,a,l);p0=pts_baseline_prob0(eta,a,l);arg1=a;arg2=l;
   case 'POISSON'
    lp=y.*log(m)-m-gammaln(y+1);p0=exp(-m);arg1=NaN;arg2=NaN;
   case 'NB2'
    kk=sizeNB;lp=gammaln(y+kk)-gammaln(kk)-gammaln(y+1)+kk*(log(kk)-log(kk+m))+y.*(log(m)-log(kk+m));
    p0=exp(kk*(log(kk)-log(kk+m)));arg1=kk;arg2=NaN;
  end
  sq=(y-m).^2;[~,ix]=sort(m);q=zeros(1,5);
  for h=1:5, ii=ix(floor((h-1)*numel(y)/5)+1:floor(h*numel(y)/5));q(h)=sum(sq(ii))/sum(v(ii));end
  [cov,miss]=sim_count_coverage90(y,m,type,arg1,arg2);
  tail5=sim_count_tail_probability(m,type,arg1,arg2,5);tail10=sim_count_tail_probability(m,type,arg1,arg2,10);
  R=table(string(scenario),string(dgp),a,l,r,o.nTrain,o.hidden,string(model),a,l,...
   mean(abs(y-m)),mean(abs(E.m-m)),mean(log(v)+sq./v),-mean(lp),mean(sq./v),mean(y==0),mean(p0),...
   mean(E.v./E.m),mean(m),mean(v),ep,vep,etaCap,mean(cov,'omitnan'),miss,mean(y>=5),mean(y>=10),mean(tail5),mean(tail10),...
   q(1),q(2),q(3),q(4),q(5),'VariableNames',{'Scenario','DGP','Alpha','Lambda','Replication','SampleSize','HiddenSize','Model','FittedAlpha','FittedLambda','MAE_Y','MAE_m','DSS','NLS','Pearson','ObservedZero','PredictedZero','TrueDispersion','PredictedMean','PredictedVariance','MeanEpoch','VarianceEpoch','EtaCap','RefCoverage90','CoverageMissing','ObservedTail5','ObservedTail10','PredictedTail5','PredictedTail10','VarianceRatioQ1','VarianceRatioQ2','VarianceRatioQ3','VarianceRatioQ4','VarianceRatioQ5'});
 end
end
