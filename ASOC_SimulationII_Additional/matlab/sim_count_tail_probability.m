function prob=sim_count_tail_probability(mu,type,arg1,arg2,threshold)
% Conditional Pr(Y >= threshold) from specified REFERENCE count distribution.
% PTS uses the exact PGF coefficient recurrence for probabilities 0..threshold-1.
% Hybrid variance correction does not define this PMF: use reference PTS law.
assert(threshold>=1 && threshold==floor(threshold));
mu=mu(:);assert(all(isfinite(mu)&mu>0));
switch upper(type)
 case 'POISSON'
  pmf=exp(-mu);p=pmf;
  for k=1:threshold-1
   pmf=pmf.*mu/k;p=p+pmf;
  end
 case 'NB2'
  kk=arg1;pmf=(kk./(kk+mu)).^kk;p=pmf;
  for k=1:threshold-1
   pmf=pmf.*((k-1+kk)/k).*(mu./(kk+mu));
   p=p+pmf;
  end
 case 'PTS'
  a=arg1;l=arg2;
  eta=pts_eta_for_mean(mu,a,l);
  q=l*exp(eta)/(1+l);L=(1+l)^a;
  pmf=pts_baseline_prob0(eta,a,l);
  p=pmf;
  % Recurrence for conditional PTS mass p_k:
  % k p_k = sum_{j=1}^k j c_j p_{k-j}, with log PGF=sum c_j z^j+constant.
  v=cell(threshold,1);v{1}=pmf;
  coef=zeros(numel(mu),threshold-1);
  if threshold>1
   coef(:,1)=L*a*q;
   for j=2:threshold-1
    coef(:,j)=coef(:,j-1).*q*(j-1-a)/j;
   end
  end
  for k=1:threshold-1
   t=zeros(numel(mu),1);
   for j=1:k
    t=t+j.*coef(:,j).*v{k-j+1};
   end
   pmf=t/k;v{k+1}=pmf;p=p+pmf;
  end
 otherwise
  error('Unknown reference distribution: %s',type);
end
prob=min(1,max(0,1-p));
end
