function [K,m,V]=pts_canonical(eta,a,l)
% Exact PTS cumulant and derivatives on canonical parameter scale.
% Strict domain eta < log(1+1/l).
if ~(a>0 && a<1 && l>0),error('Invalid PTS shape');end
if any(~isfinite(eta(:))) || any(eta(:)>=log1p(1/l)),error('PTS domain violation');end
u=1+l*(1-exp(eta));
if any(u(:)<=0),error('PTS domain violation');end
K=1-u.^a;
m=a*l*exp(eta).*u.^(a-1);
V=m.*(1+(1-a)*l*exp(eta)./u);
end
