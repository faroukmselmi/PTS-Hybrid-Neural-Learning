function fit=michigan_nb2_fit(X,y,poissonBeta)
% NB2 negative-binomial GLM, log mean X*beta and Var(Y|X)=mu+mu^2/k.
% Full NB2 likelihood with log(k) unrestricted; training observations only.
y=y(:);X=full(X);p=size(X,2);
mu0=exp(min(18,max(-25,X*poissonBeta)));
v=max(var(y)-mean(y),0.01);
k0=max(.02,min(1e4,mean(mu0)^2/v));
x0=[poissonBeta(:);log(k0)];
options=optimset('Display','off','MaxIter',600,'MaxFunEvals',1800, ...
 'TolX',1e-7,'TolFun',1e-7);
[theta,fval,exitflag]=fminsearch(@objective,x0,options);
fit=struct('beta',theta(1:p),'k',exp(theta(end)), ...
 'exitflag',exitflag,'nll',fval);
function L=objective(z)
 lp=X*z(1:p); logk=z(end);
 if ~all(isfinite(z))|| any(abs(lp)>22)||abs(logk)>18
  L=1e9+sum(z.^2);return;
 end
 k=exp(logk);mu=exp(lp);
 logden=log(k+mu);
 ll=gammaln(y+k)-gammaln(k)-gammaln(y+1) ...
   +k*(log(k)-logden)+y.*(lp-logden);
 if any(~isfinite(ll)),L=1e9+sum(z.^2);else
  % Tiny non-intercept ridge to damp implausible extrapolation.
  L=-mean(ll)+1e-6*sum(z(2:p).^2);
 end
end
end
