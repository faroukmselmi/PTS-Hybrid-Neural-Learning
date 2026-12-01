function fit=sales_nb2_fit(X,y,poissonBeta)
% Reviewer NB2 baseline: iterative regression + scalar size likelihood.
% Avoids high-dimensional fminsearch with dummy-encoded identifiers.
y=y(:);[n,p]=size(X);b=poissonBeta(:);
k=max(.05,min(1e4,mean(y)^2/max(var(y)-mean(y),.01)));
for outer=1:12
 for iter=1:35
  eta=max(-20,min(14,X*b));mu=exp(eta);
  w=max(1e-8,mu./(1+mu/k));
  g=X'*((y-mu)./(1+mu/k))/n;
  H=X'*(w.*X)/n+1e-5*eye(p);
  delta=H\g;
  if norm(delta)<1e-6*(1+norm(b)),break;end
  L0=nbnll(b,k);ok=false;
  for h=0:15
   test=b+2^(-h)*delta;
   if nbnll(test,k)<L0
    b=test;ok=true;break;
   end
  end
  if ~ok,break;end
 end
 kk=fminbnd(@(t)nbnll(b,exp(t)),log(.02),log(1e5), ...
  optimset('TolX',1e-5,'Display','off'));
 knew=exp(kk);
 if abs(log(knew/k))<1e-4,k=knew;break;end
 k=knew;
end
fit=struct('beta',b,'k',k,'exitflag',1,'nll',nbnll(b,k));
 function out=nbnll(bb,sz)
  e=X*bb;
  if any(~isfinite(e))||any(abs(e)>22)||~isfinite(sz)||sz<=0
   out=1e12;return;
  end
  m=exp(e);den=log(sz+m);
  ll=gammaln(y+sz)-gammaln(sz)-gammaln(y+1)+sz*(log(sz)-den)+y.*(e-den);
  out=-mean(ll)+1e-5*sum(bb(2:end).^2);
 end
end
