function z=pts_softplus(x)
z=max(x,0)+log1p(exp(-abs(x)));
end
