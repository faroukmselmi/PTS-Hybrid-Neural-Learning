function test_sales_two_neural()
rng(17,'twister');X=[ones(120,1),randn(120,2)*.1];y=mod((1:120)',7)+1;
A=struct('X',X(1:80,:),'y',y(1:80)); B=struct('X',X(81:end,:),'y',y(81:end));
o=sales_joint_settings('quick');o.epochs=2;o.varEpochs=2;
nn=sales_nb2_nn_train(A,B,2,o);[mu,v,lp,p0]=sales_nb2_nn_predict(nn,B.X,B.y);
assert(all(isfinite(mu)&mu>0&v>=mu&isfinite(lp)&p0>=0&p0<=1));
[z,vf,base]=sales_pure_pts_nn_train(A,B,.5,1,o);
[eta,mu,v]=pts_hybrid_predict(z.net,z.beta,B.X,.5,1,base.etaCap);
vc=pts_var_predict(vf.net,B.X,mu,v,vf.bound);
assert(all(eta<base.etaCap & isfinite(mu)&mu>0&isfinite(vc)&vc>=mu));
fprintf('PASS: NB2 Neural and Pure PTS Neural.\n');
end
