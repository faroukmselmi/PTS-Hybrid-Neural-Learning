function S=additional_one(o,scenario,a,l,r,oracle,boost)
% Fresh paired data; never use archived model scores as paired observations.
s=1+strcmp(scenario,'B');j=find(all(abs(o.shapePairs-[a,l])<1e-10,2),1);
seed=8260811+1000000*s+10000*j+10*r;
T=additional_sample(o.nTrain,scenario,a,l,seed);V=additional_sample(o.nValid,scenario,a,l,seed+2);E=additional_sample(o.nTest,scenario,a,l,seed+4);o.seed=seed+6;
S=table();mu=max(mean(T.y),1e-9);m=mu*ones(size(E.y));add('InterceptOnlyPoisson',m,m,'Poisson',NaN,[],0);
pb=sim2_poisson_fit(T.X,T.y);nb=sim2_nb2_fit(T.X,T.y,pb);
m=exp(max(-25,min(18,E.X*pb)));add('PoissonGLM',m,m,'Poisson',NaN,[],0);
[m,v]=sim2_nb2_predict(nb,E.X);add('NB2GLM',m,v,'NB2',nb.k,[],0);
for type={'Poisson','NB2'}
 typ=type{1};b=pb;k=NaN;if strcmp(typ,'NB2'),b=nb.beta;k=nb.k;end
 for pure=[false,true]
  bb=b;if pure,bb=zeros(size(b));bb(1)=log(mu);end
  f=sim2_log_neural(T,V,bb,k,o);m=sim2_log_neural_predict(f,E.X);v=m;if isfinite(k),v=m+m.^2/k;end
  if pure,nm=['Pure' typ 'Neural'];else,nm=[typ 'Hybrid'];end
  add(nm,m,v,typ,k,[],f.epoch);
 end
end
cap=min(log1p(1/l)-1e-5,pts_eta_for_mean(max([prctile(T.y,99.5),5*mean(T.y),3]),a,l));
g=pts_glm_fit(T.X,T.y,a,l);g.beta=sim2_constrain_beta(g.beta,T.X,cap);g.etaCap=cap;
eta=E.X*g.beta;[~,m,v]=pts_canonical(eta,a,l);add('CanonicalPTSGLM',m,v,'PTS',NaN,eta,0);
[~,mt,vt]=pts_canonical(T.X*g.beta,a,l);[~,mv,vv]=pts_canonical(V.X*g.beta,a,l);
fv=pts_var_train(T,V,struct('m',mt,'v',vt),struct('m',mv,'v',vv),a,l,o);
vc=pts_var_predict(fv.net,E.X,m,v,fv.bound);add('PTSGLM_VarianceOnly',m,vc,'PTS',NaN,eta,fv.epoch);
for names={'FrozenBetaHybrid','AlternatingHybrid','PurePTSNeural'}
 nm=names{1};b=g;opt=o;opt.alternate=strcmp(nm,'AlternatingHybrid');
 if strcmp(nm,'PurePTSNeural'),b.beta=zeros(size(g.beta));b.beta(1)=min(cap-1e-5,pts_eta_for_mean(mu,a,l));end
 f=pts_hybrid_train_alternating(T,V,b,a,l,opt);
 [~,mt,vt]=pts_hybrid_predict(f.net,f.beta,T.X,a,l,cap);[~,mv,vv]=pts_hybrid_predict(f.net,f.beta,V.X,a,l,cap);[eta,m,v]=pts_hybrid_predict(f.net,f.beta,E.X,a,l,cap);
 add([nm '_MeanOnly'],m,v,'PTS',NaN,eta,f.epoch);
 fv=pts_var_train(T,V,struct('m',mt,'v',vt),struct('m',mv,'v',vv),a,l,opt);
 vc=pts_var_predict(fv.net,E.X,m,v,fv.bound);add(nm,m,vc,'PTS',NaN,eta,f.epoch);
end
if oracle
 for expanded=[false,true]
  b=additional_oracle_fit(T,a,l,expanded);X=E.X;nm='PTSGLM_ExactSupport';
  if expanded,X=additional_oracle_design(X);nm='OracleExpandedPTSGLM';end
  eta=X*b;[~,m,v]=pts_canonical(eta,a,l);add(nm,m,v,'PTS',NaN,eta,0);
 end
end
if boost,[m,ep]=additional_boost(T,V,E);add('PoissonBoosting',m,m,'Poisson',NaN,[],ep);end
assert(height(S)==15+2*oracle+boost && numel(unique(S.Model))==height(S));
 function add(name,m,v,type,k,eta,ep)
  y=E.y;assert(all(isfinite(m)&m>0&isfinite(v)&v>0));
  switch type
   case 'PTS',lp=pts_pgf_logpmf(y,eta,a,l);
   case 'Poisson',lp=y.*log(m)-m-gammaln(y+1);
   case 'NB2',lp=gammaln(y+k)-gammaln(k)-gammaln(y+1)+k*(log(k)-log(k+m))+y.*(log(m)-log(k+m));
  end
  sq=(y-m).^2;vals=[mean(abs(y-m)),mean(abs(E.m-m)),sqrt(mean((E.m-m).^2)),mean(log(v)+sq./v),-mean(lp)];assert(all(isfinite(vals)));
  S=[S;table(string(scenario),a,l,r,o.nTrain,o.hidden,string(name),vals(1),vals(2),vals(3),vals(4),vals(5),ep,seed,'VariableNames',{'Scenario','Alpha','Lambda','Replication','SampleSize','HiddenSize','Model','MAE_Y','MAE_m','RMSE_m','DSS','NLS','Epoch','DataSeed'})];
 end
end
