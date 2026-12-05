function logp=pts_pgf_logpmf(y,eta,a,l)
% Exact PTS probability recursion from the conditional PGF.
% log G_i(z) = A_i^a - (1+l)^a*(1-q_i*z)^a.
% Uses coefficient recursion with p_k=p_0*b_k to avoid underflow.
y=y(:);eta=eta(:);
assert(numel(y)==numel(eta) && all(y>=0 & y==floor(y)));
[~,~,~]=pts_canonical(eta,a,l);
q=l*exp(eta)/(1+l);
logp0=(1+l-l*exp(eta)).^a-(1+l)^a;
N=numel(y);M=max(y);b=zeros(N,M+1);b(:,1)=1;
% a_j positive for a in (0,1); recursion a_j = a_{j-1}*q*(j-1-a)/j.
if M>=1
  aj=(1+l)^a*a*q;
  A=zeros(N,M);
  for j=1:M
    if j>1,aj=aj.*q*(j-1-a)/j;end
    A(:,j)=aj;
  end
  for k=1:M
    s=zeros(N,1);
    for j=1:k
      s=s+j*A(:,j).*b(:,k-j+1);
    end
    b(:,k+1)=s/k;
  end
end
ind=sub2ind(size(b),(1:N)',y+1);
val=b(ind);
logp=logp0+log(max(val,realmin));
end
