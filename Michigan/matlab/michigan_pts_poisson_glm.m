function beta=michigan_pts_poisson_glm(X,y)
% Independent Poisson baseline, no external toolbox.
[n,p]=size(X); beta=zeros(p,1);beta(1)=log(max(mean(y),1e-9));
for k=1:80
 z=max(-25,min(18,X*beta));m=exp(z);
 g=(X'*(m-y))/n; H=(X'*(m.*X))/n+1e-7*eye(p);
 delta=-(H\g); if norm(delta)<1e-8*(1+norm(beta)),break;end
 obj=mean(m-y.*z);accepted=false;
 for j=0:25
  t=2^-j;b=beta+t*delta;zz=max(-25,min(18,X*b));mm=exp(zz);
  if mean(mm-y.*zz)<=obj+1e-10,beta=b;accepted=true;break;end
 end
 if ~accepted,break;end
end
end
