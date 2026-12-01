function report=sim2_check_initial_gradients(T,glm,a,l,seed)
% Compare analytic gradient w.r.t. network output bias and a readout weight
% to a central finite difference of the exact PTS canonical objective.
% The output layer is zero-initialized; hidden-layer gradients at initialization
% are therefore also zero, by design.
net=pts_init_hybrid(size(T.X,2)-1,seed,16);
N=min(100,numel(T.y)); X=T.X(1:N,:);y=T.y(1:N);
[~,mu,~,cache]=pts_hybrid_predict(net,glm.beta,X,a,l,glm.etaCap);
z=(mu-y).*cache.der/N;
analytic=[sum(z);cache.h2(:,1)'*z];
epsVal=1e-5;
numeric=zeros(2,1);
for j=1:2
 u=net;v=net;
 if j==1,u.bout=u.bout+epsVal;v.bout=v.bout-epsVal;
 else,u.v(1)=u.v(1)+epsVal;v.v(1)=v.v(1)-epsVal;end
 ep=pts_hybrid_predict(u,glm.beta,X,a,l,glm.etaCap);
 em=pts_hybrid_predict(v,glm.beta,X,a,l,glm.etaCap);
 [kp,~,~]=pts_canonical(ep,a,l);[km,~,~]=pts_canonical(em,a,l);
 numeric(j)=(mean(kp-y.*ep)-mean(km-y.*em))/(2*epsVal);
end
err=abs(analytic-numeric)./max(1e-7,abs(analytic)+abs(numeric));
report=table(["OutputBias";"ReadoutWeight1"],analytic,numeric,err,...
 'VariableNames',{'Parameter','AnalyticGradient','FiniteDifference','RelativeDifference'});
if any(~isfinite(err))||any(err>1e-3)
 warning('Gradient check relative discrepancy exceeds 1e-3');
end
end
