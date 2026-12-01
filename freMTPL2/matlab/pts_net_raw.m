function [raw,h1,h2]=pts_net_raw(net,X)
Z=X(:,2:end);
h1=tanh(Z*net.W1+net.b1');
h2=tanh(h1*net.W2+net.b2');
raw=h2*net.v+net.bout;
end
