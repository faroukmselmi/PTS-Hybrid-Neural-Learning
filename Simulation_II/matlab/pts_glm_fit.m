function fit=pts_glm_fit(X,y,a,l)
% Canonical PTS GLM; exact score X'*(m-y) and Hessian X'*diag(V)*X.
[n,p]=size(X);theta=zeros(p,1);theta(1)=pts_eta_for_mean(max(mean(y),1e-9),a,l);
etaMax=log1p(1/l)-1e-7;
prev=inf;history=nan(100,1);
for k=1:100
 eta=X*theta;
 [K,m,var]=pts_canonical(eta,a,l);
 obj=mean(K-y.*eta);history(k)=obj;
 gradient=X'*(m-y)/n;
 H=(X'*(var.*X))/n+1e-9*eye(p);
 delta=-(H\gradient);
 if norm(delta)<1e-9*(1+norm(theta)),break;end
 accepted=false;
 for j=0:28
  t=2^(-j);trial=theta+t*delta;et=X*trial;
  if any(et>=etaMax),continue;end
  [Kt,~,~]=pts_canonical(et,a,l);
  ot=mean(Kt-y.*et);
  if isfinite(ot) && ot<=obj+1e-11
   theta=trial;accepted=true;break;
  end
 end
 if ~accepted,break;end
 if abs(prev-obj)<1e-11,break;end
 prev=obj;
end
fit=struct('beta',theta,'iterations',k,'history',history(1:k), ...
 'alpha',a,'lambda',l,'method','ExactCanonical');
end
