function fit=pts_hybrid_train_alternating(T,V,glm,a,l,opts)
% Compare frozen beta (manuscript) and alternating beta/NN under same
% exact PTS canonical loss. Alternating stores epoch-zero baseline.
net=pts_init_hybrid(size(T.X,2)-1,opts.seed);
beta=glm.beta; param={'W1','b1','W2','b2','v','bout'};
M=net;S=net;
for j=1:numel(param)
 key=param{j};M.(key)=zeros(size(net.(key)));S.(key)=M.(key);
end
[eta,mu]=pts_hybrid_predict(net,beta,V.X,a,l,glm.etaCap);
[K,~,~]=pts_canonical(eta,a,l);
bestLoss=mean(K-V.y.*eta);best=struct('net',net,'beta',beta, ...
 'epoch',0,'valLoss',bestLoss,'validationSSE',sum((mu-V.y).^2));
bad=0;step=0;history=nan(opts.epochs+1,5);
quadratic=strcmpi(opts.selectMetric,'QuadraticValidation');
if quadratic,bestMetric=best.validationSSE;else,bestMetric=bestLoss;end
% Preserve the original absolute improvement rule on the residual scale.
residualTolerance=opts.minImprovement*sqrt(numel(V.y));
history(1,:)=[0,bestLoss,best.validationSSE,0,0];
for ep=1:opts.epochs
 rng(opts.seed+ep,'twister');perm=randperm(numel(T.y));
 for start=1:opts.batch:numel(perm)
  ids=perm(start:min(numel(perm),start+opts.batch-1));
  xx=T.X(ids,:);yy=T.y(ids);
  [~,mu,~,cache]=pts_hybrid_predict(net,beta,xx,a,l,glm.etaCap);
  dl=(mu-yy).*cache.der/numel(ids);
  g=net;g.v=cache.h2'*dl+opts.weightDecay*net.v;
  g.bout=sum(dl);
  dz2=(dl*net.v').*(1-cache.h2.^2);
  g.W2=cache.h1'*dz2+opts.weightDecay*net.W2;
  g.b2=sum(dz2,1)';
  dz1=(dz2*net.W2').*(1-cache.h1.^2);
  g.W1=cache.Z'*dz1+opts.weightDecay*net.W1;
  g.b1=sum(dz1,1)';
  gn=0;
  for j=1:numel(param),v=g.(param{j});gn=gn+sum(v(:).^2);end
  clip=max(1,sqrt(gn)/5);step=step+1;
  for j=1:numel(param)
   key=param{j};grad=g.(key)/clip;
   M.(key)=.9*M.(key)+.1*grad;
   S.(key)=.999*S.(key)+.001*grad.^2;
   mh=M.(key)/(1-.9^step);vh=S.(key)/(1-.999^step);
   net.(key)=net.(key)-opts.learningRate*mh./(sqrt(vh)+1e-8);
  end
 end
 delta=0;
 if opts.alternate && mod(ep,opts.betaEvery)==0
  [beta,delta]=pts_alt_update_beta(beta,net,T,V,a,l,opts.betaRidge,glm.etaCap);
 end
 [eta,mu]=pts_hybrid_predict(net,beta,V.X,a,l,glm.etaCap);
 [K,~,~]=pts_canonical(eta,a,l);
 loss=mean(K-V.y.*eta);sse=sum((mu-V.y).^2);
 history(ep+1,:)=[ep,loss,sse,delta,norm(beta-glm.beta)];
 if quadratic
  metric=sse;
  threshold=max(0,sqrt(bestMetric)-residualTolerance)^2;
 else
  metric=loss;threshold=bestMetric-opts.minImprovement;
 end
 if isfinite(metric) && metric < threshold
  bestMetric=metric;bestLoss=loss;best=struct('net',net,'beta',beta, ...
    'epoch',ep,'valLoss',loss,'validationSSE',sse);bad=0;
 else,bad=bad+1;end
 if bad>=opts.patience,break;end
end
fit=best;fit.selectionMetric=opts.selectMetric;fit.history=history(1:ep+1,:);fit.method='Canonical PTS alternating';
end
