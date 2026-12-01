function fit=michigan_nb2_nn_train(T,V,k,opts)
% Pure two-hidden-layer NB2 network; fixed training-only NB2-GLM size.
% Exact NB2 negative log likelihood, validation NLL early stopping.
assert(isfinite(k)&&k>0);
net=pts_init_hybrid(size(T.X,2)-1,opts.seed+902);
intercept=log(max(mean(T.y),1e-8));
par={'W1','b1','W2','b2','v','bout'};M=net;S=net;
for j=1:numel(par),key=par{j};M.(key)=zeros(size(net.(key)));S.(key)=M.(key);end
fit=struct('net',net,'intercept',intercept,'k',k,'epoch',0,'validationNLL',Inf);
step=0;bad=0;
for ep=0:opts.epochs
 if ep>0
  rng(opts.seed+7000+ep,'twister');ids=randperm(numel(T.y));
  for st=1:opts.batch:numel(ids)
   ix=ids(st:min(numel(ids),st+opts.batch-1));X=T.X(ix,:);y=T.y(ix);
   [raw,h1,h2]=pts_net_raw(net,X);
   eta0=intercept+raw;eta=max(-20,min(15,eta0));mu=exp(eta);
   dl=((mu-y)./(1+mu/k)).*(eta0>-20 & eta0<15)/numel(ix);
   g=net;g.v=h2'*dl+opts.weightDecay*net.v;g.bout=sum(dl);
   dz2=(dl*net.v').*(1-h2.^2);
   g.W2=h1'*dz2+opts.weightDecay*net.W2;g.b2=sum(dz2,1)';
   dz1=(dz2*net.W2').*(1-h1.^2);
   g.W1=X(:,2:end)'*dz1+opts.weightDecay*net.W1;g.b1=sum(dz1,1)';
   gn=0;for j=1:numel(par),q=g.(par{j});gn=gn+sum(q(:).^2);end
   clip=max(1,sqrt(gn)/5);step=step+1;
   for j=1:numel(par)
    key=par{j};q=g.(key)/clip;
    M.(key)=.9*M.(key)+.1*q;S.(key)=.999*S.(key)+.001*q.^2;
    net.(key)=net.(key)-opts.learningRate*(M.(key)/(1-.9^step))./ ...
       (sqrt(S.(key)/(1-.999^step))+1e-8);
   end
  end
 end
 candidate=struct('net',net,'intercept',intercept,'k',k,'epoch',ep);
 [~,~,lp]=michigan_nb2_nn_predict(candidate,V.X,V.y);score=-mean(lp);
 if isfinite(score)&&score<fit.validationNLL-opts.minImprovement
  fit=candidate;fit.validationNLL=score;bad=0;
 else,bad=bad+1;end
 if bad>=opts.patience,break;end
end
assert(isfinite(fit.validationNLL),'NB2 neural fit failed');
end
