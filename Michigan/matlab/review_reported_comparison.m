function A=review_reported_comparison()
% Seven verified archived models plus two reported aggregate-only rows.
review_saved_results();
root=fileparts(fileparts(mfilename('fullpath')));
A=readtable(fullfile(root,'results','Michigan_NineModel_ReportedComparison.csv'),'TextType','string');
disp(A);
fprintf('Seven archived models verified; two reported aggregates are not independently verified.\n');
end
