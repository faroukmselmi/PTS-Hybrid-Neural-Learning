function fit=michigan_poisson_nn_train(T,V,poissonBeta,opts)
% Independent Poisson NN baseline, trained by Poisson negative log-likelihood.
% All features are EXACTLY the training-only Michigan X matrix used by the PTS.
% In particular no test data or labels participate in parameter tuning.
p=size(T.X,2)-1;
net=pts_init_hybrid(p,opts.seed+902);
par={'W1','b1','W2','b2','v','bout'};
M=net; S=net;
for j=1:numel(par)
 key=par{j};M.(key)=zeros(size(net.(key)));S.(key)=zeros(size(net.(key)));
end
best=struct('net',net,'beta',poissonBeta,'epoch',0,'validationNLL',Inf);
step=0;bad=0;
for ep=0:opts.epochs
 if ep>0
  rng(opts.seed+7000+ep,'twister');ids=randperm(numel(T.y));
  for st=1:opts.batch:numel(ids)
   ix=ids(st:min(numel(ids),st+opts.batch-1));
   X=T.X(ix,:);y=T.y(ix);
   [raw,h1,h2]=pts_net_raw(net,X);
   eta=max(-20,min(15,X*poissonBeta+1.5*tanh(raw)));
   mu=exp(eta);
   dl=(mu-y).*1.5.*(1-tanh(raw).^2)/numel(ix);
   g=net;
   g.v=h2'*dl+opts.weightDecay*net.v;g.bout=sum(dl);
   dz2=(dl*net.v').*(1-h2.^2);
   g.W2=h1'*dz2+opts.weightDecay*net.W2;g.b2=sum(dz2,1)';
   dz1=(dz2*net.W2').*(1-h1.^2);
   g.W1=X(:,2:end)'*dz1+opts.weightDecay*net.W1;g.b1=sum(dz1,1)';
   gn=0;
   for j=1:numel(par),v=g.(par{j});gn=gn+sum(v(:).^2);end
   factor=max(1,sqrt(gn)/5);step=step+1;
   for j=1:numel(par)
    key=par{j};q=g.(key)/factor;
    M.(key)=.9*M.(key)+.1*q;
    S.(key)=.999*S.(key)+.001*q.^2;
    net.(key)=net.(key)-opts.learningRate*(M.(key)/(1-.9^step))./ ...
                 (sqrt(S.(key)/(1-.999^step))+1e-8);
   end
  end
 end
 mu=michigan_poisson_nn_predict(net,poissonBeta,V.X);
 score=mean(mu-V.y.*log(max(mu,realmin))+gammaln(V.y+1));
 if score<best.validationNLL-opts.minImprovement
  best=struct('net',net,'beta',poissonBeta,'epoch',ep,'validationNLL',score);bad=0;
 else
  bad=bad+1;
 end
 if bad>=opts.patience,break;end
end
fit=best;
end
