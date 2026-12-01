function D=sales_reviewer_paired(T)
% Descriptive split-to-split variability, NOT 95% confidence intervals:
% repeated random splits share observations, hence are dependent.
ref=T(T.Model=="PoissonGLM",:);D=table();
names=unique(T.Model,'stable');
for j=1:numel(names)
 V=T(T.Model==names(j),:);
 [~,ir,iv]=intersect(ref.Split,V.Split,'stable');
 for metric={'MAE','DSS','NegativeLogScore'}
  nm=metric{1};diff=ref.(nm)(ir)-V.(nm)(iv);
  row=table(names(j),string(nm),numel(diff),mean(diff),median(diff), ...
   prctile(diff,10),prctile(diff,90),sum(diff>0), ...
    'VariableNames',{'Model','Metric','PairedSplits','MeanImprovement', ...
    'MedianImprovement','P10Improvement','P90Improvement','SplitsBetter'});
  D=[D;row]; %#ok<AGROW>
 end
end
end
