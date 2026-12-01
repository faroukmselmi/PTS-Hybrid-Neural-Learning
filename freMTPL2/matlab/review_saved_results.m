function A=review_saved_results()
% Review the archived 100,000-policy experiment without fitting models.
root=fileparts(fileparts(mfilename('fullpath')));
R=readtable(fullfile(root,'results','freMTPL2_Summary.csv'),'TextType','string');
A=readtable(fullfile(root,'results','freMTPL2_Aggregate.csv'),'TextType','string');
assert(height(R)==180 && height(A)==9);
assert(isequal(unique(R.Split),(1:20)'));
assert(height(unique(R(:,{'Split','Model'})))==180);
assert(all(isfinite(R.MAE)&isfinite(R.DSS)&isfinite(R.NegativeLogScore)));
B=sales_reviewer_aggregate(R);
assert(isequal(A.Model,B.Model)&&all(B.Splits==20));
for c={'MeanMAE','MeanDSS','MeanNegativeLogScore','MeanPearsonDispersion'}
 key=c{1};assert(all(abs(A.(key)-B.(key))<1e-10));
end
disp(A(:,{'Model','Splits','MeanMAE','MeanDSS','MeanNegativeLogScore'}));
fprintf('Verified 20 saved paired splits and 180 model-level rows (nine models).\n');
end
