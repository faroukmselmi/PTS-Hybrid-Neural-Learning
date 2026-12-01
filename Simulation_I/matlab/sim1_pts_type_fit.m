function fit=sim1_pts_type_fit(X,y,a,l)
% PTS-type quasi-likelihood, NONCANONICAL log-mean link: m=exp(X*gamma).
% Uses PTS mean-scale V(m) but makes no full-PMF assumption.
% Quasi-score: sum X_i*m_i*(y_i-m_i)/V(m_i) = 0.
% Fisher scoring matrix sum X_i X_i' m_i^2/V(m_i).
[n,p]=size(X);z=sim2_poisson_fit(X,y);prev=Inf;
for k=1:80
 mu=exp(max(-20,min(16,X*z)));
 et=pts_eta_for_mean(mu,a,l);[~,~,v]=pts_canonical(et,a,l);
 score=X'*(mu.*(y-mu)./v)/n;
 H=X'*((mu.^2./v).*X)/n+1e-8*eye(p);
 step=H\score;
 if norm(step)<1e-8*(1+norm(z)),break;end
 % Damped Fisher scoring with a mean-scale quasi-deviance surrogate.
 % Check the norm of quasi-score, not the full PTS likelihood.
 accepted=false;
 for ls=0:15
  zz=z+(2^-ls)*step;
  mm=exp(max(-20,min(16,X*zz)));
  ee=pts_eta_for_mean(mm,a,l);[~,~,vv]=pts_canonical(ee,a,l);
  sc=X'*(mm.*(y-mm)./vv)/n;
  if norm(sc)<=norm(score)+1e-10,z=zz;accepted=true;break;end
 end
 if ~accepted
  % Fallback to a short damped update; stopping is explicitly diagnosed.
  z=z+min(.01,1/(1+norm(step)))*step;
 end
 if abs(prev-norm(score))<1e-9,break;end
 prev=norm(score);
end
mu=exp(max(-20,min(16,X*z)));
et=pts_eta_for_mean(mu,a,l);[~,~,v]=pts_canonical(et,a,l);
sc=X'*(mu.*(y-mu)./v)/n;
fit=struct('beta',z,'iterations',k,'scoreNorm',norm(sc),'method','PTS-type-log-link');
end
