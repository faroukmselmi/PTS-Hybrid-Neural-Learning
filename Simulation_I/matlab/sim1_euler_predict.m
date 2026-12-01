function [mu,v]=sim1_euler_predict(eta,E)
% Predictions consistent with the SAME piecewise-linear Euler inverse link.
% E.psi(j)=psi_E(E.m(j)), strictly increasing.  No exact K' used here.
eta=eta(:);
if any(~isfinite(eta)) || any(eta<E.psi(1)) || any(eta>E.psi(end))
 error('Euler test predictor outside prespecified Euler interpolation grid');
end
mu=interp1(E.psi,E.m,eta,'linear');
% Piecewise-constant reciprocal link derivative between grid knots.
[~,ix]=histc(eta,[-inf;E.psi(2:end-1);inf]);
ix=max(1,min(numel(E.m)-1,ix));
slope=(E.psi(ix+1)-E.psi(ix))./(E.m(ix+1)-E.m(ix));
v=1./slope;
if any(~isfinite(mu)|~isfinite(v)|mu<=0|v<=0)
 error('Invalid Euler mean or variance');
end
end
