function [ia,iv,it]=sales_split(n,seed)
% Paired random 60/20/20 split; 20 independent seeded repeats.
rng(seed,'twister');order=randperm(n)';
nTrain=floor(.60*n);nValid=floor(.20*n);
ia=order(1:nTrain);iv=order(nTrain+1:nTrain+nValid);
it=order(nTrain+nValid+1:end);
assert(isempty(intersect(ia,iv))&&isempty(intersect(ia,it))&&isempty(intersect(iv,it)));
end
