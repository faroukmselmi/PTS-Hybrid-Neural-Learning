function A=review_reported_comparison()
root=fileparts(fileparts(mfilename('fullpath')));
A=review_saved_results();
A=A(:,{'Model','MeanMAE','MeanDSS','MeanNegativeLogScore'});
A.Evidence=repmat("Archived split-level results",height(A),1);
B=readtable(fullfile(root,'reported','AdditionalNeural_ReportedTable18.csv'),'TextType','string');
B.Evidence=repmat("Reported rounded aggregate only",height(B),1);
A=[A;B];disp(A);
fprintf('Seven archived models verified; two reported aggregates are not independently verified.\n');
end
