function [beta,t]=michigan_constrain_beta(beta,Xtrain,etaCap)
% Training-only convex safeguard: for any bounded preprocessed features
% within training observed bounds, X*beta <= etaCap.
% Each covariate is clipped/scaled using training statistics in design.m.
if size(Xtrain,2)==1
 beta(1)=min(beta(1),etaCap-1e-5);t=1;return;
end
maxAbs=full(max(abs(Xtrain(:,2:end)),[],1))';
maxAbs=max(maxAbs,1e-12);
base=beta(1);if base>=etaCap-1e-5,base=etaCap-1e-5;end
bound=sum(abs(beta(2:end)).*maxAbs);
t=min(1,max(0,(etaCap-1e-5-base)/max(bound,realmin)));
beta=[base;t*beta(2:end)];
end
