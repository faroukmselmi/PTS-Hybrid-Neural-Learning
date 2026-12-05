function p0=pts_baseline_prob0(eta,a,l)
% P(Y=0|eta) under genuine PTS PGF, numerically stable.
u=1+l*(1-exp(eta));
p0=exp(u.^a-(1+l)^a);
end
