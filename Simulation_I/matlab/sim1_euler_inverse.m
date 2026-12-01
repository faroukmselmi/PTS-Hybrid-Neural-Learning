function E=sim1_euler_inverse(a,l,mLow,mHigh,N)
% Explicit EULER integration of psi'(m)=1/V(psi(m)) on the mean scale.
% Initial anchor exact at the geometric midpoint; this isolates Euler error.
% For comparison with exact inverse, build a natural-parameter -> mean map.
assert(mLow>0&&mHigh>mLow&&N>=100);
m=linspace(mLow,mHigh,N)';[~,center]=min(abs(m-sqrt(mLow*mHigh)));
psi=zeros(N,1);psi(center)=pts_eta_for_mean(m(center),a,l);
for i=center:N-1
 [~,~,v]=pts_canonical(psi(i),a,l);
 psi(i+1)=psi(i)+(m(i+1)-m(i))/v;
 if psi(i+1)>=log1p(1/l)-1e-9,psi(i+1)=log1p(1/l)-1e-9;end
end
for i=center:-1:2
 [~,~,v]=pts_canonical(psi(i),a,l);
 psi(i-1)=psi(i)-(m(i)-m(i-1))/v;
end
% Enforce strict monotonicity only as numerical safety (report violations).
nonMono=sum(diff(psi)<=0);
if nonMono>0,error('Euler inverse non-monotone: increase N or narrow mean range');end
E=struct('m',m,'psi',psi,'mLow',mLow,'mHigh',mHigh,'N',N,...
 'nonMonotone',nonMono,'anchorMean',m(center));
end
