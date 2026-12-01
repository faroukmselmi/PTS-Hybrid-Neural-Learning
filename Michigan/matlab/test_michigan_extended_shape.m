function test_michigan_extended_shape
 o=michigan_joint_settings('final');
 assert(numel(o.coarseAlpha)==10 && numel(o.coarseLambda)==11);
 assert(numel(o.coarseAlpha)*numel(o.coarseLambda)==110);
 assert(o.coarseAlpha(1)==.05 && o.coarseLambda(end)==5000);
 assert(all(diff(o.coarseAlpha)>0) && all(diff(o.coarseLambda)>0));
 assert(~o.expandBoundary && o.maxLambdaScreen==5000);
 assert(all(o.coarseAlpha>0 & o.coarseAlpha<1));
 assert(all(o.coarseLambda>0));
 test_systematic_shape;
 fprintf('PASS: extended coarse-to-fine shape grid and limits.\n');
end
