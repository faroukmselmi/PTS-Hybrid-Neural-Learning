function v=pts_var_predict(net,X,mu,base,c)
if c==0,v=base;return;end
[raw,~,~]=pts_net_raw(net,X);
v=max(1e-9,mu+max(0,base-mu).*exp(c*tanh(raw)));
end
