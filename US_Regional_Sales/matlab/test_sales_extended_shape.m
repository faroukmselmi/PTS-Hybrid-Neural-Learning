function test_sales_extended_shape
 o=sales_joint_settings('final');
 assert(numel(o.coarseAlpha)==10 && numel(o.coarseLambda)==11);
 assert(numel(o.coarseAlpha)*numel(o.coarseLambda)==110);
 assert(o.coarseAlpha(1)==.05 && o.coarseLambda(end)==5000);
 assert(all(diff(o.coarseAlpha)>0) && all(diff(o.coarseLambda)>0));
 assert(all(o.coarseAlpha>0 & o.coarseAlpha<1) && all(o.coarseLambda>0));
 assert(o.maxLambdaScreen==5000 && ~o.expandBoundary);
 eta=pts_eta_for_mean(4.5,.2,1000);
 [~,m,v]=pts_canonical(eta,.2,1000);
 assert(abs(m-4.5)<1e-7 && v>=m);
 y=[0;1;2;4;8];z=repmat(eta,numel(y),1);
 fast=pts_validation_logscore_fast(y,z,.2,1000);
 slow=-mean(pts_pgf_logpmf(y,z,.2,1000));
 assert(isfinite(fast) && abs(fast-slow)<1e-8);
 fprintf('PASS: extended 110-pair grid, PTS moments, and exact log scores.\n');
end
