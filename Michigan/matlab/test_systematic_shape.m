function test_systematic_shape
% Test equivalence of baseline-coefficient and observationwise PMF.
y=[0;1;2;3;4;7;12];eta=[-.4;-.35;-.3;-.2;-.1;-.03;0];
for pair=[.2 20;.3 2;.8 5]'
 a=pair(1);l=pair(2); 
 if any(eta>=log1p(1/l)),eta(:)=min(eta,log1p(1/l)-.1);end
 old=pts_pgf_logpmf(y,eta,a,l);
 [K,~,~]=pts_canonical(eta,a,l);
 new=pts_baseline_logpmf_fast(y,a,l)+y.*eta-K;
 assert(max(abs(old-new))<1e-7,'Baseline recurrence mismatch');
end
assert(numel(michigan_joint_settings('final').coarseAlpha)*...
 numel(michigan_joint_settings('final').coarseLambda)==110);
assert(min(michigan_joint_settings('final').coarseAlpha)<.2);
assert(max(michigan_joint_settings('final').coarseLambda)==5000);
fprintf('PASS: exact exponential tilting and 110 coarse-grid candidates.\n');
end
