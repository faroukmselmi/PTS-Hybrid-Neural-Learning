function [beta,change]=pts_alt_update_beta(beta,net,T,V,a,l,ridge,etaCap)
% Newton/Fisher beta step with the fixed, training-derived softplus cap.
X=T.X;yv=T.y;
[raw,~,~]=pts_net_raw(net,X);
scale=pts_softplus(-raw)/log(2);
eta=etaCap-(etaCap-X*beta).*scale;
if any(~isfinite(eta)) || any(eta>=etaCap),change=0;return;end
[K,m,v]=pts_canonical(eta,a,l);
pen=diag([0;ones(size(X,2)-1,1)]);
U=X'*((m-yv).*scale)/numel(yv)+ridge*pen*beta;
H=X'*((v.*scale.^2).*X)/numel(yv)+ridge*pen+1e-8*eye(size(X,2));
delta=-(H\U);obj=mean(K-yv.*eta)+.5*ridge*(beta'*pen*beta);
change=0;
for k=0:22
 step=2^(-k);b=beta+step*delta;
 % The design is clipped using training-only feature limits; constrain
 % the whole rectangle, not just observed validation feature rows.
 [b,~]=michigan_constrain_beta(b,X,etaCap);
 etg=X*b;
 if any(etg>=etaCap),continue;end
 et=etaCap-(etaCap-etg).*scale;
 try
  [Kt,~,~]=pts_canonical(et,a,l);
  vobj=mean(Kt-yv.*et)+.5*ridge*(b'*pen*b);
 catch,continue;end
 if isfinite(vobj) && vobj<=obj+1e-11
  change=norm(b-beta);beta=b;return;
 end
end
end
