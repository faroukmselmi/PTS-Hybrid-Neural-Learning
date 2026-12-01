function s=pts_validation_logscore_fast(y,eta,a,l)
% Exact tilted distribution log-score with baseline PMF computed once.
y=y(:);eta=eta(:);
[K,~,~]=pts_canonical(eta,a,l);
lp0=pts_baseline_logpmf_fast(y,a,l);
s=-mean(lp0 + y.*eta - K);
end
