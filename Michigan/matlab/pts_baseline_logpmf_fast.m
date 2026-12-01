function lp=pts_baseline_logpmf_fast(y,a,l)
% Vectorized exact baseline PTS mass at eta=0, from PGF coefficients.
% One recurrence per (alpha,lambda), not one recurrence per observation.
y=y(:);assert(all(y>=0 & y==fix(y)),'Counts must be nonnegative integers');
q=l/(1+l);B=(1+l)^a;M=max(y);
% log G0(z) = 1 - B*(1-q*z)^a
% p_k=p0*b_k; b0=1 and b_k=1/k sum_j j a_j b_(k-j).
b=zeros(M+1,1);b(1)=1;A=zeros(M,1);
if M>0
 aj=B*a*q;
 for j=1:M
  if j>1,aj=aj*q*(j-1-a)/j;end
  A(j)=aj;
 end
 for k=1:M
  b(k+1)=sum((1:k)'.*A(1:k).*b(k:-1:1))/k;
 end
end
lp=1-B+log(max(b(y+1),realmin));
end
