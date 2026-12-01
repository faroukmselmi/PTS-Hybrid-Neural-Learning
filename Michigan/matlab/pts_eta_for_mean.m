function eta=pts_eta_for_mean(m,a,l)
% Vectorized monotone bisection inversion of K'(eta)=m.
assert(all(m(:)>0));lo=-50*ones(size(m));hi=(log1p(1/l)-1e-10)*ones(size(m));
for k=1:100
 mid=(lo+hi)/2;[~,mm]=pts_canonical(mid,a,l);
 mask=mm<m;lo(mask)=mid(mask);hi(~mask)=mid(~mask);
end
eta=(lo+hi)/2;
end
