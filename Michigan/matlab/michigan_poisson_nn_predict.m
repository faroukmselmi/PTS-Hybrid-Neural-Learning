function mu=michigan_poisson_nn_predict(net,beta,X)
% Same baseline-plus-two-hidden-layer architecture as Sales Poisson NN.
% Neural mean shift is bounded by +/-1.5; last layer initialized to zero.
raw=pts_net_raw(net,X);
eta=max(-20,min(15,X*beta+1.5*tanh(raw)));
mu=exp(eta);
end
