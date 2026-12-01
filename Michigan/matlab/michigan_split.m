function [ia,iv,it]=michigan_split(n,seed)
% Repeated holdout for cross-sectional roadway segments; not a temporal claim.
rng(seed,'twister');ord=randperm(n)';ntr=floor(.7*n);nv=floor(.15*n);
ia=ord(1:ntr);iv=ord(ntr+1:ntr+nv);it=ord(ntr+nv+1:end);
assert(isempty(intersect(ia,iv))&&isempty(intersect(ia,it))&&isempty(intersect(iv,it)));
end
