function fit=sim1_euler_fit(X,y,a,l,E,start)
% Approximate canonical score with interpolated Euler inverse psi_E(m).
% Preserve variance identity V_E=1/psi'_E using derivative of same
% piecewise-linear interpolation. Distinguish from exact PTS Hessian.
[n,p]=size(X);beta=start(:);etaLimit=log1p(1/l)-1e-6;
for k=1:90
 eta=X*beta;
 if any(eta>=etaLimit),error('Euler beta outside PTS domain');end
 [mu,v]=approx(eta);
 score=X'*(mu-y)/n;
 H=X'*(v.*X)/n+1e-8*eye(p);
 d=-(H\score);
 if norm(d)<1e-8*(1+norm(beta)),break;end
 curr=norm(score);accepted=false;
 for ls=0:25
  trial=beta+2^-ls*d;z=X*trial;
  if any(z>=etaLimit),continue;end
  [mt,~]=approx(z);st=X'*(mt-y)/n;
  if norm(st)<=curr+1e-10,beta=trial;accepted=true;break;end
 end
 if ~accepted,break;end
end
[~,v]=approx(X*beta);[~,muExact]=pts_canonical(X*beta,a,l);
fit=struct('beta',beta,'iterations',k,'meanErrAtFit',max(abs(muExact-approxMean(X*beta))), ...
 'varianceRange',[min(v),max(v)]);
function mm=approxMean(z)
 mm=interp1(E.psi,E.m,z,'linear','extrap');
end
function [mm,vv]=approx(z)
 mm=approxMean(z);if any(mm<=0),error('Euler grid insufficient');end
 [~,ix]=histc(z,[-inf;E.psi(2:end-1);inf]);
 ix=max(1,min(numel(E.m)-1,ix));
 dpsi=(E.psi(ix+1)-E.psi(ix))./(E.m(ix+1)-E.m(ix));
 vv=1./dpsi;
end
end
