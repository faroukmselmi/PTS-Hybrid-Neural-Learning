function fit=pts_var_train(T,V,meanTrain,meanValid,a,l,opts)
% Train a separate variance correction network on DSS.
% Variance = mean + (K''-mean)*exp(c*tanh(g)).
% If validation DSS fails to improve, select zero correction.
p=size(T.X,2)-1;h=opts.hidden;
rng(opts.seed+501,'twister');net=struct('W1',.05*randn(p,h), ...
 'b1',zeros(h,1),'W2',.05*randn(h,h),'b2',zeros(h,1), ...
 'v',zeros(h,1),'bout',0);
par={'W1','b1','W2','b2','v','bout'};
M=net;S=net;
for j=1:numel(par)
 M.(par{j})=zeros(size(net.(par{j})));
 S.(par{j})=zeros(size(net.(par{j})));
end
baseTr=meanTrain.v;baseVa=meanValid.v;
baseScore=mean(log(max(baseVa,1e-12))+(V.y-meanValid.m).^2./max(baseVa,1e-12));
best=struct('net',net,'bound',0,'epoch',0,'validationDSS',baseScore);
history=[];
for ic=1:numel(opts.varBounds)
 c=opts.varBounds(ic);local=net;LM=M;LS=S;step=0;bad=0; bestForBound=inf;
 for ep=1:opts.varEpochs
  rng(opts.seed+ic*1000+ep,'twister');ids=randperm(numel(T.y));
  for st=1:opts.batch:numel(ids)
   ix=ids(st:min(numel(ids),st+opts.batch-1));xx=T.X(ix,:);yy=T.y(ix);
   m=meanTrain.m(ix);d=max(0,baseTr(ix)-m);
   [raw,h1,h2]=pts_net_raw(local,xx);
   z=c*tanh(raw); e=exp(z);v=max(1e-9,m+d.*e);
   % derivative of DSS wrt raw (not the PTS full log likelihood)
   dl=(1-(yy-m).^2./v).*(d.*e./v).*c.*(1-tanh(raw).^2)/numel(ix);
   g=local;g.v=h2'*dl+opts.weightDecay*local.v;
   g.bout=sum(dl);dz2=(dl*local.v').*(1-h2.^2);
   g.W2=h1'*dz2+opts.weightDecay*local.W2;g.b2=sum(dz2,1)';
   dz1=(dz2*local.W2').*(1-h1.^2);
   g.W1=xx(:,2:end)'*dz1+opts.weightDecay*local.W1;
   g.b1=sum(dz1,1)';
   gn=0;for j=1:numel(par),vv=g.(par{j});gn=gn+sum(vv(:).^2);end
   clip=max(1,sqrt(gn)/5);step=step+1;
   for j=1:numel(par)
    key=par{j};q=g.(key)/clip;
    LM.(key)=.9*LM.(key)+.1*q;
    LS.(key)=.999*LS.(key)+.001*q.^2;
    mh=LM.(key)/(1-.9^step);sh=LS.(key)/(1-.999^step);
    local.(key)=local.(key)-opts.varLR*mh./(sqrt(sh)+1e-8);
   end
  end
  vv=pts_var_predict(local,V.X,meanValid.m,baseVa,c);
  score=mean(log(vv)+(V.y-meanValid.m).^2./vv);
  history(end+1,:)=[c,ep,score]; %#ok<AGROW>
  if score<best.validationDSS-opts.minImprovement
   best=struct('net',local,'bound',c,'epoch',ep,'validationDSS',score);
  end
  if score<bestForBound-opts.minImprovement
   bestForBound=score;bad=0;
  else,bad=bad+1;end
  if bad>=opts.varPatience,break;end
 end
end
fit=best;fit.history=history;fit.baseValidationDSS=baseScore;
end
