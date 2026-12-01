function A=review_saved_results()
% Inspect the original final experiment without fitting any model.
root=fileparts(fileparts(mfilename('fullpath')));p=fullfile(root,'results');
A=readtable(fullfile(p,'SimulationI_Aggregate.csv'),'TextType','string');
T=readtable(fullfile(p,'SimulationI_Detailed.csv'),'TextType','string');
C=readtable(fullfile(p,'SimulationI_Completion.csv'),'TextType','string');
V=readtable(fullfile(p,'Estimator_Validity.csv'),'TextType','string');
assert(height(A)==75 && height(T)==37500 && height(C)==15);
assert(all(A.R==500) && all(C.Completed==500) && all(C.Expected==500));
assert(height(V)==75 && all(V.ValidMAE==500 & V.ValidDSS==500 & V.ValidNLS==500));
[G,~]=findgroups(T(:,{'DGP','Alpha','Lambda','Model'}));
assert(all(splitapply(@numel,T.Replication,G)==500));
assert(all(splitapply(@(x)numel(unique(x)),T.Replication,G)==500));
disp(A(:,{'DGP','Alpha','Lambda','Model','R','MeanMAE_Y','MeanMAE_TrueMean','MeanDSS','MeanNLS'}));
fprintf('Verified 7500 saved datasets and 37500 model-level rows.\n');
end
