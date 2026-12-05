function [cover,miss]=sim_count_coverage90(y,mu,type,arg1,arg2)
% Central equal-tail nominal 90% intervals from a FULL reference PMF.
% Type 'PTS', 'POISSON', or 'NB2'. No interval is claimed for the corrected
% hybrid moment-only variance. Report reference-PTS interval separately.
y=y(:);mu=mu(:);n=numel(y);
if strcmpi(type,'PTS')
 eta=pts_eta_for_mean(max(mu,1e-12),arg1,arg2);
 [~,~,cover]=sim_pts_pmf_cdf(y,eta,arg1,arg2);
 miss=mean(isnan(cover));return;
end
if strcmpi(type,'POISSON')
 prob=exp(-mu);
elseif strcmpi(type,'NB2')
 k=arg1;prob=(k./(k+mu)).^k;
else,error('Unknown distribution');end
cdf=prob;lo=nan(n,1);hi=nan(n,1);
lo(cdf>=.05)=0;hi(cdf>=.95)=0;
maxY=max(300,round(max(mu+15*sqrt(max(mu,1)))));
maxY=min(maxY,3000);
for j=1:maxY
 if strcmpi(type,'POISSON')
  prob=prob.*mu/j;
 else
  prob=prob.*((j-1+k)/j).*(mu./(mu+k));
 end
 cdf=cdf+prob;
 mask=isnan(lo)&cdf>=.05;lo(mask)=j;
 mask=isnan(hi)&cdf>=.95;hi(mask)=j;
 if all(~isnan(hi)),break;end
end
cover=double(y>=lo & y<=hi);
cover(isnan(lo)|isnan(hi))=NaN;
miss=mean(isnan(cover));
end
