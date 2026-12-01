function fit=michigan_pts_safe_fit(A,B,C,a,l,o)
% C is accepted only for backward compatibility, NOT inspected or used.
% No information from validation/test labels or test covariates is used.
if nargin<6,error('Pass settings as sixth argument.');end
fit=pts_glm_fit(A.X,A.y,a,l);
[etaCap,meanCap]=michigan_mean_cap(A.y,a,l,o);
[fit.beta,shrink]=michigan_constrain_beta(fit.beta,A.X,etaCap);
fit.etaCap=etaCap;fit.meanCap=meanCap;fit.slopeShrink=shrink;
assert(all(A.X*fit.beta<etaCap),'Training eta cap violated');
% The validation and test design uses training-derived clipping bounds.
end
