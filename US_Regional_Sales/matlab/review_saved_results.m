function A=review_saved_results()
root=fileparts(fileparts(mfilename('fullpath')));
T=readtable(fullfile(root,'results','Sales_Summary.csv'),'TextType','string');
A=readtable(fullfile(root,'results','Sales_Aggregate.csv'),'TextType','string');
assert(height(T)==140 && height(A)==7);
for j=1:height(A)
 s=T(T.Model==A.Model(j),:);
 assert(isequal(sort(s.Split),(1:20)'));
 assert(all(isfinite([s.MAE;s.DSS;s.NegativeLogScore])));
 assert(max(abs([mean(s.MAE)-A.MeanMAE(j),mean(s.DSS)-A.MeanDSS(j),mean(s.NegativeLogScore)-A.MeanNegativeLogScore(j)]))<1e-9);
end
assert(numel(unique(A.Model))==7);
disp(A(:,{'Model','Splits','MeanMAE','MeanDSS','MeanNegativeLogScore'}));
fprintf('Verified 20 saved paired splits and 140 model-level rows (seven models).\n');
end
