function [b,flag]=additional_oracle_fit(T,a,l,expanded)
% Convex exact canonical objective. Conservative box containing all features.
% Unlike the hybrid baseline, this oracle has no response-derived mean cap.
if expanded
 X=additional_oracle_design(T.X);
 lo=[repmat(-.25,1,4),-sqrt(.5),-1/48,-1/16];
 hi=[repmat(.25,1,4),sqrt(.5),1/24,1/16];
else
 X=T.X;lo=repmat(-.25,1,4);hi=-lo;
end
p=numel(lo);bits=dec2bin(0:2^p-1,p)-'0';C=[ones(size(bits,1),1),lo+bits.*(hi-lo)];
cap=log1p(1/l)-1e-7; b0=zeros(p+1,1);b0(1)=min(cap-1e-5,pts_eta_for_mean(max(mean(T.y),1e-9),a,l));
opts=optimoptions('fmincon','Algorithm','interior-point','Display','off','SpecifyObjectiveGradient',true,'MaxIterations',300,'OptimalityTolerance',1e-8,'ConstraintTolerance',1e-10,'StepTolerance',1e-10);
[b,~,flag]=fmincon(@obj,b0,C,repmat(cap,size(C,1),1),[],[],[],[],[],opts);
assert(flag>0 && all(isfinite(b)) && max(C*b)<log1p(1/l),'Oracle optimization failed or inadmissible.');
 function [f,g]=obj(b)
  eta=X*b;
  % fmincon may try infeasible iterates; tangent extension outside cap
  % prevents numerical domain errors. Feasible optimum uses exact loss.
  t=min(eta,cap);[K,m,~]=pts_canonical(t,a,l);
  f=mean(K-T.y.*t+(m-T.y).*(eta-t));g=X'*(m-T.y)/numel(T.y);
 end
end
