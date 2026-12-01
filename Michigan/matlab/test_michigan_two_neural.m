function test_michigan_two_neural()
% Small synthetic test, independent of archived results.
rng(12,'twister');X=[ones(80,1),randn(80,2)];y=double(rand(80,1)<.4);
A=struct('X',X(1:60,:),'y',y(1:60));B=struct('X',X(61:end,:),'y',y(61:end));
o=michigan_joint_settings('quick');o.epochs=2;o.varEpochs=2;
f=michigan_nb2_nn_train(A,B,2,o);[u,v,lp]=michigan_nb2_nn_predict(f,B.X,B.y);
assert(all(isfinite(lp)&u>0&v>=u));
[z,vf,b]=michigan_pure_pts_nn_train(A,B,.5,1,o);
[eta,u,v]=pts_hybrid_predict(z.net,z.beta,B.X,.5,1,b.etaCap);
assert(all(eta<b.etaCap&u>0&v>=u));
assert(all(isfinite(pts_var_predict(vf.net,B.X,u,v,vf.bound))));
fprintf('PASS: reconstructed NB2 and pure PTS neural routines.\n');
end
