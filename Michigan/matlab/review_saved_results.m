function A=review_saved_results()
root=fileparts(fileparts(mfilename('fullpath')));
f=fullfile(root,'results','results_michigan_poisson_addon_final');
T=readtable(fullfile(f,'Michigan_SevenModel_Summary.csv'),'TextType','string');
A=readtable(fullfile(f,'Michigan_SevenModel_Aggregate.csv'),'TextType','string');
assert(height(T)==140 && height(A)==7);
assert(isequal(sort(unique(T.Split)),(1:20)'));
for j=1:height(A)
 S=T(T.Model==A.Model(j),:);
 assert(height(S)==20 && numel(unique(S.Split))==20);
 assert(all(isfinite(S.MAE)&isfinite(S.DSS_Corrected)&isfinite(S.NegativeLogScore)));
 assert(max(abs([mean(S.MAE)-A.MeanMAE(j),mean(S.DSS_Corrected)-A.MeanDSS(j),mean(S.NegativeLogScore)-A.MeanNegativeLogScore(j)]))<1e-10);
end
disp(A);fprintf('Verified 20 saved paired splits and 140 model-level rows (seven models).\n');
end
