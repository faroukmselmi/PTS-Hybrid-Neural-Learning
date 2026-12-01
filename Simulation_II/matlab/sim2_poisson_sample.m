function y=sim2_poisson_sample(mu)
% Inverse transform sampler, no Statistics Toolbox required.
mu=mu(:);y=zeros(size(mu));
for i=1:numel(mu)
 if mu(i)<=0,continue;end
 threshold=exp(-mu(i));pr=1;k=-1;
 while pr>threshold
  k=k+1;pr=pr*rand;
 end
 y(i)=k;
end
end
