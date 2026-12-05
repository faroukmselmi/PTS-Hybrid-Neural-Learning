function m=sim2_log_neural_predict(f,X)
r=pts_net_raw(f.net,X);
m=exp(max(-25,min(18,X*f.beta+r)));
end
