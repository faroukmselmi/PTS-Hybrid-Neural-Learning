function [m,bestIter]=additional_boost(T,V,E)
% Poisson Newton tree boosting; choose depth and iteration on validation NLS.
% Leaves approximate a Newton update, using Poisson curvature as weights.
z=T.X(:,2:end);zv=V.X(:,2:end);ze=E.X(:,2:end);
start=log(max(mean(T.y),1e-9));best=inf;m=[];bestIter=0;
for splits=[3,7,15]
 f=start*ones(size(T.y));fv=start*ones(size(V.y));fe=start*ones(size(E.y));
 for j=0:100
  mv=exp(fv);loss=mean(mv-V.y.*fv);
  if loss<best,best=loss;m=exp(fe);bestIter=j;end
  if j==100,break;end
  mu=exp(f);target=(T.y-mu)./mu;
  tr=fitrtree(z,target,'Weights',mu,'MaxNumSplits',splits,'MinLeafSize',20,'Prune','off');
  f=clip(f+.05*predict(tr,z));fv=clip(fv+.05*predict(tr,zv));fe=clip(fe+.05*predict(tr,ze));
 end
end
end
function x=clip(x),x=max(-15,min(10,x));end
