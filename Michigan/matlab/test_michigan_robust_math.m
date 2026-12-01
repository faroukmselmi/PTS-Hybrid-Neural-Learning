function test_michigan_robust_math
% This unit test needs no workbook and does not train the real models.
rng(41);y=rnbin_local(400,1.5,2.2);X=[ones(400,1),randn(400,2)];
o=michigan_joint_settings('quick');
[a,l]=deal(.26,300);
[c,mcap]=michigan_mean_cap(y,a,l,o);
assert(isfinite(c)&&mcap>0);
beta=[pts_eta_for_mean(mean(y),a,l);.4;-.2];
[b,t]=michigan_constrain_beta(beta,X,c);
assert(all(X*b<c) && t>=0 && t<=1);
nb=michigan_nb2_fit(X,y,[log(mean(y));0;0]);
[mu,v,lp]=michigan_nb2_predict(nb,X,y);
assert(all(isfinite(mu))&&all(v>=mu)&&all(isfinite(lp)));
% NB2 score checks: normalized probabilities for an intercept only NB2.
f=struct('beta',log(1.7),'k',2.8);
k=(0:200)';[~,~,lp]=michigan_nb2_predict(f,ones(numel(k),1),k);
assert(abs(sum(exp(lp))-1)<1e-8,'NB2 probabilities fail to normalize');
net=pts_init_hybrid(2,7);
[et,mm]=pts_hybrid_predict(net,b,X,a,l,c);
assert(max(abs(mm-pts_canonical_mean(X*b,a,l)))<1e-9);
assert(all(et<c));
fprintf('PASS: NB2 PMF, PTS training-only cap, and zero-softplus nesting.\n');
end
function m=pts_canonical_mean(eta,a,l)
[~,m]=pts_canonical(eta,a,l);
end
function y=rnbin_local(n,k,mu)
% deterministic gamma-poisson simulation requires Statistics Toolbox;
% avoid that dependency in this smoke test with simple counts.
y=max(0,round(mu+sqrt(mu+mu^2/k)*randn(n,1)));
end
