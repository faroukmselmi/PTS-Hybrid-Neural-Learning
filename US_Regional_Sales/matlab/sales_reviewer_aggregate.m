function A=sales_reviewer_aggregate(T)
names=unique(T.Model,'stable');A=table();
for j=1:numel(names)
 S=T(T.Model==names(j),:);
 row=table(names(j),height(S),mean(S.MAE), ...
  mean(S.DSS),mean(S.NegativeLogScore),mean(S.PearsonDispersion), ...
  'VariableNames',{'Model','Splits', ...
  'MeanMAE','MeanDSS','MeanNegativeLogScore','MeanPearsonDispersion'});
 A=[A;row]; %#ok<AGROW>
end
end
