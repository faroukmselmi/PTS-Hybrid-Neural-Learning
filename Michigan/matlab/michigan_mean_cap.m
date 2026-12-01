function [etaCap,meanCap]=michigan_mean_cap(y,a,l,o)
% Cap determined ONLY from training responses; prespecified policy.
% Limits catastrophic mean extrapolation near the canonical domain boundary.
meanCap=max([prctile(y,o.meanCapQuantile), ...
 o.meanCapFloorMultiplier*mean(y),3]);
etaCap=pts_eta_for_mean(meanCap,a,l);
etaCap=min(etaCap,log1p(1/l)-1e-5);
end
