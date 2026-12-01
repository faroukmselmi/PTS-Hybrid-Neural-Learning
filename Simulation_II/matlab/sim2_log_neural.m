function fit=sim2_log_neural(T,V,b,k,o)
% Reconstructed Poisson/NB2 residual neural reference with fixed GLM anchor.
net=pts_init_hybrid(size(T.X,2)-1,o.seed+902,o.hidden);
keys={'W1','b1','W2','b2','v','bout'};M=net;S=net;
for j=1:numel(keys),q=keys{j};M.(q)=zeros(size(net.(q)));S.(q)=M.(q);end
fit=struct('net',net,'beta',b,'epoch',0);best=mean(abs(V.y-sim2_log_neural_predict(fit,V.X)));bad=0;t=0;
for ep=1:o.epochs
 rng(o.seed+7000+ep,'twister');p=randperm(numel(T.y));
 for st=1:o.batch:numel(p)
  ix=p(st:min(numel(p),st+o.batch-1));X=T.X(ix,:);y=T.y(ix);
  [raw,h1,h2]=pts_net_raw(net,X);eta=X*b+raw;m=exp(max(-25,min(18,eta)));
  d=(m-y)/numel(ix);if isfinite(k),d=d./(1+m/k);end
  d=d.*(eta>-25 & eta<18);g=net;
  g.v=h2'*d+o.weightDecay*net.v;g.bout=sum(d);
  d2=(d*net.v').*(1-h2.^2);g.W2=h1'*d2+o.weightDecay*net.W2;g.b2=sum(d2,1)';
  d1=(d2*net.W2').*(1-h1.^2);g.W1=X(:,2:end)'*d1+o.weightDecay*net.W1;g.b1=sum(d1,1)';
  norm2=0;for j=1:numel(keys),z=g.(keys{j});norm2=norm2+sum(z(:).^2);end
  clip=max(1,sqrt(norm2)/5);t=t+1;
  for j=1:numel(keys)
   q=keys{j};z=g.(q)/clip;M.(q)=.9*M.(q)+.1*z;S.(q)=.999*S.(q)+.001*z.^2;
   net.(q)=net.(q)-o.learningRate*(M.(q)/(1-.9^t))./(sqrt(S.(q)/(1-.999^t))+1e-8);
  end
 end
 candidate=struct('net',net,'beta',b,'epoch',ep);score=mean(abs(V.y-sim2_log_neural_predict(candidate,V.X)));
 if isfinite(score)&&score<best-o.minImprovement,fit=candidate;best=score;bad=0;else,bad=bad+1;end
 if bad>=o.patience,break;end
end
end
