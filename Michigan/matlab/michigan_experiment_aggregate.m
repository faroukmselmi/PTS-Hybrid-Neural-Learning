function Aggregate=michigan_experiment_aggregate(T,prefix)
% Descriptive paired summaries.
names=unique(T.Model,'stable');N=numel(names);
Aggregate=table('Size',[N 7], 'VariableTypes',{'string','double','double','double','double','double','double'}, ...
 'VariableNames',{'Model','Splits','MeanMAE','MeanDSS','MeanLogScore','MedianMAE','MeanDispersion'});
for j=1:N
 S=T(T.Model==names(j),:);
 Aggregate.Model(j)=names(j);Aggregate.Splits(j)=height(S);
 Aggregate.MeanMAE(j)=mean(S.MAE);Aggregate.MeanDSS(j)=mean(S.DSS_Corrected);
 Aggregate.MeanLogScore(j)=mean(S.NegativeLogScore);
 Aggregate.MedianMAE(j)=median(S.MAE);
 Aggregate.MeanDispersion(j)=mean(S.PearsonDispersion);
end
writetable(Aggregate,[prefix '_Aggregate.csv']);
end
