function mu=sales_poisson_nn_predict(net,beta,X)
raw=pts_net_raw(net,X);
eta=max(-20,min(15,X*beta+1.5*tanh(raw)));
mu=exp(eta);
end
