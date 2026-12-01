function y=sim2_pts_sample(eta,a,l)
% Exact compound-Poisson sampling of conditional PTS counts.
% PGF exp{A(eta)^a-(1+l-l*exp(eta)*z)^a}.
% Number of clusters ~ Pois(r); tilted-Sibuya cluster sizes.
% Sibuya tilt: Pr(J=k)=(-1)^(k+1)*binom(a,k)*q^k/[1-(1-q)^a].
eta=eta(:);n=numel(eta);q=l*exp(eta)/(1+l);
assert(all(q>0 & q<1));
rate=(1+l)^a*(-expm1(a*log1p(-q)));
y=zeros(n,1);
for i=1:n
 % Poisson inversion: efficient for the tested (a,l) configurations.
 lim=exp(-rate(i));prodU=1;N=-1;
 while prodU>lim
  N=N+1;prodU=prodU*rand;
 end
 den=-expm1(a*log1p(-q(i)));
 p1=a*q(i)/den;
 for j=1:N
  u=rand;prob=p1;cum=prob;k=1;
  while u>cum
   prob=prob*q(i)*(k-a)/(k+1);
   k=k+1;cum=cum+prob;
   if k>100000,error('Tempered-Sibuya sampling failed to terminate');end
  end
  y(i)=y(i)+k;
 end
end
end
