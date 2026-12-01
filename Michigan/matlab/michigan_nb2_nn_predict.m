function [mu,v,lp,zeroProb]=michigan_nb2_nn_predict(fit,X,y)
% Pure NB2 neural mean: no covariate-dependent GLM offset.
raw=pts_net_raw(fit.net,X);
eta=max(-20,min(15,fit.intercept+raw));
mu=exp(eta);k=fit.k;
v=mu+mu.^2/k;
zeroProb=exp(-k*log1p(mu/k));
if nargin<3||isempty(y),lp=nan(size(mu));return;end
y=y(:);
ld=log(k+mu);
lp=gammaln(y+k)-gammaln(k)-gammaln(y+1)+ ...
    k*(log(k)-ld)+y.*(eta-ld);
end
