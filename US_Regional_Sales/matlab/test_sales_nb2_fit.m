function test_sales_nb2_fit()
% Regression test for NB2 syntax, dimensions, positivity and finite likelihood.
rng(17, 'twister');
n=200; X=[ones(n,1),randn(n,3)];
y=double(poissrnd_local(exp(0.3+0.1*X(:,2))));
b=sales_pts_poisson_glm(X,y);
fit=sales_nb2_fit(X,y,b);
assert(all(isfinite(fit.beta)) && numel(fit.beta)==size(X,2));
assert(isfinite(fit.k) && fit.k>0);
[m,v,logp]=sales_nb2_predict(fit,X,y);
assert(all(isfinite(m)) && all(m>0));
assert(all(isfinite(v)) && all(v>=m));
assert(all(isfinite(logp)));
disp('PASS NB2 fit/predict syntax, dimensions and finite outputs.');
end

function y=poissrnd_local(mu)
% Toolbox-free Poisson generator, sufficient for this small unit test.
y=zeros(size(mu));
for i=1:numel(mu)
 L=exp(-mu(i)); prodU=1;k=0;
 while prodU>L
  k=k+1;prodU=prodU*rand;
 end
 y(i)=k-1;
end
end
