function [fit,vf,base]=michigan_pure_pts_nn_train(A,B,a,l,opts)
% Same canonical PTS loss, mean cap, quadratic validation selection, variance correction
% and 16x16 network as frozen hybrid, but intercept-only reference.
% No estimated covariate slopes enter the mean network.
[cap,meanCap]=michigan_mean_cap(A.y,a,l,opts);
eta0=min(pts_eta_for_mean(max(mean(A.y),1e-8),a,l),cap-1e-8);
base=struct('beta',[eta0;zeros(size(A.X,2)-1,1)], ...
 'etaCap',cap,'meanCap',meanCap);
opts.alternate=false;
fit=pts_hybrid_train_alternating(A,B,base,a,l,opts);
[~,ma,va]=pts_hybrid_predict(fit.net,fit.beta,A.X,a,l,cap);
[~,mb,vb]=pts_hybrid_predict(fit.net,fit.beta,B.X,a,l,cap);
vf=pts_var_train(A,B,struct('m',ma,'v',va),struct('m',mb,'v',vb),a,l,opts);
end
