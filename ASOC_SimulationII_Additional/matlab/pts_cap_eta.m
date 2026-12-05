function eta=pts_cap_eta(eta,cap)
% Bound natural parameter at cap. Train-only fitted cap, no test outcome use.
% Non-smooth clipping is reported as a model safeguard, not ordinary MLE.
eta=min(cap-1e-8,eta);
end
