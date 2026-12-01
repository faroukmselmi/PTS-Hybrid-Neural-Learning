function test_michigan_poisson_addon
% Deterministic smoke test; does not require the Michigan workbook.
rng(42,'twister');n=90;p=2;X=[ones(n,1),randn(n,p)];
y=double(rand(n,1)<.3)+double(rand(n,1)<.08);
T=struct('X',X(1:60,:),'y',y(1:60));
V=struct('X',X(61:end,:),'y',y(61:end));
o=michigan_joint_settings('quick');o.epochs=3;o.patience=5;
poissonBeta=michigan_pts_poisson_glm(T.X,T.y);
fit=michigan_poisson_nn_train(T,V,poissonBeta,o);
m=michigan_poisson_nn_predict(fit.net,fit.beta,V.X);
assert(numel(m)==numel(V.y)&&all(isfinite(m))&&all(m>0));
assert(fit.epoch>=0&&fit.epoch<=o.epochs);
r=michigan_baseline_metric(1,'PoissonNeural',V.y,m,fit.epoch);
assert(isfinite(r.MAE)&&isfinite(r.NegativeLogScore));
mu0=mean(T.y);q=michigan_baseline_metric(1,'PoissonIntercept',V.y, ...
 repmat(mu0,numel(V.y),1),NaN);
assert(isfinite(q.MAE));
fprintf('PASS: neural forward/backward, Poisson scoring and intercept-only benchmark.\n');
end
