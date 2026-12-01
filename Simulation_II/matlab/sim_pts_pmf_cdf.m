function [p0,cdfY,cov90]=sim_pts_pmf_cdf(y,eta,a,l)
% PTS lower CDF at observed count, plus central 90% coverage.
% Exact PGF-coefficient recurrence. Vectorized over held-out observations;
% can be slower for extreme y. y must be nonnegative integers.
y=y(:);eta=eta(:);q=l*exp(eta)/(1+l);
L=(1+l)^a;p0=exp((1+l-l*exp(eta)).^a-L);
M=max([max(y),20]);M=min(max(M+20,30),300);
n=numel(y);p=p0;cdf=p0;
lo=nan(n,1);hi=nan(n,1);cdfY=zeros(n,1);
lo(cdf>=.05)=0;hi(cdf>=.95)=0;cdfY(y==0)=cdf(y==0);
coeff=cell(M,1);
coeff{1}=L*a*q;
for k=2:M,coeff{k}=coeff{k-1}.*q*(k-1-a)/k;end
P=cell(M+1,1);P{1}=p0;
for k=1:M
 sm=zeros(n,1);
 for j=1:k,sm=sm+j*coeff{j}.*P{k-j+1};end
 p=sm/k;P{k+1}=p;cdf=cdf+p;
 ix=isnan(lo)&cdf>=.05;lo(ix)=k;
 ix=isnan(hi)&cdf>=.95;hi(ix)=k;
 ix=y==k;cdfY(ix)=cdf(ix);
end
if any(isnan(hi)),warning('PTS CDF truncation: %d of %d quantiles unresolved',sum(isnan(hi)),n);end
cov90=double(y>=lo & y<=hi);cov90(isnan(lo)|isnan(hi))=NaN;
end
