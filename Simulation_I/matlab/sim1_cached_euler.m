function [E,maxErr]=sim1_cached_euler(a,l,ml,mh,N)
% Euler grid is independent of simulated data and reused by all replicates.
persistent cache
if isempty(cache),cache=containers.Map('KeyType','char','ValueType','any');end
key=sprintf('%.9g_%.9g_%.12g_%.12g_%d',a,l,ml,mh,N);
if ~isKey(cache,key)
 E=sim1_euler_inverse(a,l,ml,mh,N);
 err=max(abs(E.psi-pts_eta_for_mean(E.m,a,l)));
 cache(key)=struct('E',E,'err',err);
end
c=cache(key);E=c.E;maxErr=c.err;
end
