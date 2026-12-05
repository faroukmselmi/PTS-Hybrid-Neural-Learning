function D=additional_sample(n,scenario,a,l,seed)
% Independent stream per partition; training prefix is shared across sizes.
rng(seed,'twister');
if strcmp(scenario,'A')
 z=.5*rand(4,n)'-.25; X=[ones(n,1),z];
 eta=X*[-1;-.5;.3;.8;1.3]+.35*sin(pi*z(:,1))+.25*(z(:,2).^2-1/48)+.30*z(:,1).*z(:,3);
else
 z=2*rand(4,n)'-1; X=[ones(n,1),z];
 eta=-1.30+.40*sin(pi*z(:,1).*z(:,2).*(1+.75*z(:,3).^2))+.30*cos(pi*z(:,3).*z(:,4))+.25*z(:,4).^3+.20*z(:,1).^2.*z(:,4);
end
[~,m,v]=pts_canonical(eta,a,l);
rng(seed+1,'twister'); y=sim2_pts_sample(eta,a,l);
D=struct('X',X,'y',y,'m',m,'v',v);
end
