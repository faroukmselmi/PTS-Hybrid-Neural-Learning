function [eta,mu,v,cache]=pts_hybrid_predict(net,beta,X,a,l,etaCap)
% Domain-preserving softplus, with an optional training-defined mean cap.
[raw,h1,h2]=pts_net_raw(net,X);
if nargin<6||isempty(etaCap),etaCap=log1p(1/l)-1e-7;end
etaG=X*beta;d=etaCap-etaG;
if any(d<=0),error('GLM eta exceeds training-defined PTS cap');end
sp=pts_softplus(-raw);
eta=etaG+d.*(1-sp/log(2));
[~,mu,v]=pts_canonical(eta,a,l);
sg=1./(1+exp(raw));der=d.*sg/log(2);
cache=struct('Z',X(:,2:end),'h1',h1,'h2',h2,'der',der, ...
 'raw',raw,'etaG',etaG);
end
