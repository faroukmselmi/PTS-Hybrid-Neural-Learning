function [m,v,logp]=michigan_nb2_predict(fit,X,y)
eta=full(X*fit.beta);
eta=min(18,max(-25,eta));
m=exp(eta);k=fit.k;
v=m+m.^2/k;
if nargin<3||isempty(y),logp=NaN(size(m));return;end
y=y(:);logden=log(k+m);
logp=gammaln(y+k)-gammaln(k)-gammaln(y+1) ...
    +k*(log(k)-logden)+y.*(eta-logden);
end
