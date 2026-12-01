function test_sales_calibration()
% Self-contained smoke test: constructs TWO synthetic splits with all seven
% model prediction files and verifies that the output has 14 and 70 rows.
root=tempname;mkdir(root);
models={'InterceptOnlyPoisson','PoissonGLM','NB2GLM','PoissonNeural', ...
 'CanonicalPTSGLM','FrozenBetaHybrid','AlternatingHybrid'};
for s=1:2
 for j=1:7
  n=30; ids=(1:n)';y=mod(ids+s,9)+1;
  m=3.0+0.08*ids+0.01*j;v=m*(1+0.05*j);
  p0=exp(-m); % synthetic, not a genuine PTS calibration test
  P=table(ids,y,m,v,p0,'VariableNames',{'SourceRow','Observed', ...
    'PredictedMean','PredictedVariance','PredictedZeroProbability'});
  writetable(P,fullfile(root,sprintf('Split%02d_%s_Predictions.csv',s,models{j})));
 end
end
[S,B]=run_sales_calibration(root,2);
assert(height(S)==7 && height(B)==35);
T=readtable(fullfile(root,'results_sales_calibration','Sales_Calibration_BySplit.csv'));
assert(height(T)==14);
T=readtable(fullfile(root,'results_sales_calibration','Sales_Calibration_ByBin.csv'));
assert(height(T)==70);
fprintf('PASS: seven models, paired test rows, split and bin outputs.\n');
end
