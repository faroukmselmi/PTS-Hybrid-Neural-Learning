function [S,B] = run_sales_calibration(resultsDir, expectedSplits)
% RUN_SALES_CALIBRATION: post-hoc, no retraining, reviewer-revised Sales.
% [S,B] = run_sales_calibration(resultsDir)
% resultsDir: EXACT results_sales_reviewer_order_time_final directory.
% Uses saved Split##_Model_Predictions.csv, not summary-only files.
% Outputs overall, per-split, and five-bin mean/zero/variance checks.
% R2018b+ (readtable, writetable, string, isfile, isfolder).
if nargin<1 || isempty(resultsDir)
    resultsDir=fullfile(fileparts(fileparts(mfilename('fullpath'))),'results');
end
if nargin<2 || isempty(expectedSplits), expectedSplits=20;end
resultsDir=char(resultsDir);
assert(isfolder(resultsDir),'Results directory does not exist: %s',resultsDir);
models={'InterceptOnlyPoisson','PoissonGLM','NB2GLM','PoissonNeural',...
    'CanonicalPTSGLM','FrozenBetaHybrid','AlternatingHybrid'};
summaryPath=fullfile(resultsDir,'Sales_Summary.csv');
if isfile(summaryPath), prior=readtable(summaryPath); else, prior=table(); end
% Backward compatible: include both additional models when the summary
% contains them. Never silently analyze an incomplete nine-model run.
if ~isempty(prior)
    newModels={'NB2Neural','PurePTSNeural'};
    present=ismember(string(newModels),string(prior.Model));
    assert(all(present)||~any(present),'Incomplete additional neural models');
    if all(present),models=[models,newModels];end
end
allS=table(); allB=table();
for split=1:expectedSplits
    referenceRows=[]; referenceY=[];
    for j=1:numel(models)
        model=models{j};
        file=fullfile(resultsDir,sprintf('Split%02d_%s_Predictions.csv',split,model));
        assert(isfile(file),'Missing final predictions: %s',file);
        P=readtable(file);
        required={'SourceRow','Observed','PredictedMean','PredictedVariance','PredictedZeroProbability'};
        assert(all(ismember(required,P.Properties.VariableNames)), ...
            'Missing required columns in %s',file);
        ids=P.SourceRow(:);y=P.Observed(:);mu=P.PredictedMean(:);
        v=P.PredictedVariance(:);p0=P.PredictedZeroProbability(:);
        assert(~isempty(ids) && numel(unique(ids))==numel(ids), ...
            'Empty or duplicate test row IDs: %s',file);
        [ids,ord]=sort(ids);y=y(ord);mu=mu(ord);v=v(ord);p0=p0(ord);
        assert(all(isfinite(y)&y>=0&y==floor(y)), 'Invalid response in %s',file);
        assert(all(isfinite(mu)&mu>0) && all(isfinite(v)&v>0), ...
            'Invalid conditional mean/variance in %s',file);
        assert(all(isfinite(p0)&p0>=0&p0<=1), ...
            'Invalid predicted zero probabilities in %s',file);
        if isempty(referenceRows)
            referenceRows=ids;referenceY=y;
        else
            assert(isequal(referenceRows,ids) && isequal(referenceY,y), ...
                'TEST ROW MISMATCH in split %d model %s: do not merge unpaired results.',split,model);
        end
        if ~isempty(prior)
            match=prior.Split==split & strcmp(string(prior.Model),string(model));
            assert(sum(match)==1, 'Sales_Summary.csv missing/duplicated row %d %s',split,model);
            testMAE=mean(abs(y-mu));
            assert(abs(testMAE-prior.MAE(match))<1e-5, ...
                'MAE differs from final summary in split %d model %s',split,model);
        end
        sq=(y-mu).^2; zero=double(y==0);
        row=table(split,string(model),numel(y),mean(zero),mean(p0), ...
          mean(p0)-mean(zero),mean(y),mean(mu),mean(sq),mean(v), ...
          mean(sq)/mean(v),mean(sq./v), ...
          'VariableNames',{'Split','Model','NTest','ObservedZero','PredictedZero', ...
          'ZeroBiasPredMinusObs','ObservedMean','PredictedMean', ...
          'MeanSquaredResidual','MeanPredictedVariance', ...
          'SquaredResidualToVariance','MeanPearsonResidual'});
        allS=[allS;row]; %#ok<AGROW>
        % Model-specific equal-count bins, including bins with almost identical means.
        [~,order]=sort(mu); n=numel(mu); bin=zeros(n,1);
        bin(order)=min(5,ceil((1:n)'*5/n));
        for b=1:5
            ix=bin==b;
            z=table(split,string(model),b,sum(ix),mean(mu(ix)),mean(y(ix)), ...
                mean(zero(ix)),mean(p0(ix)),mean(sq(ix)),mean(v(ix)), ...
                mean(sq(ix))/mean(v(ix)),mean(sq(ix)./v(ix)), ...
              'VariableNames',{'Split','Model','Bin','NBin','MeanPredictedMean', ...
              'MeanObservedCount','ObservedZero','PredictedZero', ...
              'MeanSquaredResidual','MeanPredictedVariance', ...
              'VarianceRatio','MeanPearsonResidual'});
            allB=[allB;z]; %#ok<AGROW>
        end
    end
    fprintf('Sales calibration: verified split %d / %d, %d matched models\n',split,expectedSplits,numel(models));
end
out=fullfile(resultsDir,'results_sales_calibration');
if ~isfolder(out),mkdir(out);end
writetable(allS,fullfile(out,'Sales_Calibration_BySplit.csv'));
writetable(allB,fullfile(out,'Sales_Calibration_ByBin.csv'));
S=table();B=table();
for j=1:numel(models)
    t=allS(strcmp(cellstr(allS.Model),models{j}),:);
    assert(height(t)==expectedSplits,'Wrong number of splits for %s',models{j});
    % Mean of split-wise ratios plus pooled ratio: both are labeled distinctly.
    row=table(string(models{j}),height(t),mean(t.ObservedZero),mean(t.PredictedZero), ...
         mean(t.ZeroBiasPredMinusObs),mean(t.ObservedMean),mean(t.PredictedMean), ...
         mean(t.MeanSquaredResidual),mean(t.MeanPredictedVariance), ...
         mean(t.MeanSquaredResidual)/mean(t.MeanPredictedVariance), ...
         mean(t.SquaredResidualToVariance),mean(t.MeanPearsonResidual), ...
         'VariableNames',{'Model','NSplits','ObservedZero','PredictedZero', ...
         'ZeroBiasPredMinusObs','ObservedMean','PredictedMean', ...
         'MeanSquaredResidual','MeanPredictedVariance', ...
         'PooledVarianceRatio','MeanSplitVarianceRatio','MeanPearsonResidual'});
    S=[S;row]; %#ok<AGROW>
    for b=1:5
        z=allB(strcmp(cellstr(allB.Model),models{j}) & allB.Bin==b,:);
        assert(height(z)==expectedSplits,'Missing bin %d for %s',b,models{j});
        r=table(string(models{j}),b,mean(z.MeanPredictedMean), ...
          mean(z.MeanObservedCount),mean(z.ObservedZero),mean(z.PredictedZero), ...
          mean(z.MeanSquaredResidual),mean(z.MeanPredictedVariance), ...
          mean(z.MeanSquaredResidual)/mean(z.MeanPredictedVariance), ...
          'VariableNames',{'Model','Bin','MeanPredictedMean','MeanObservedCount', ...
          'ObservedZero','PredictedZero','MeanSquaredResidual', ...
          'MeanPredictedVariance','VarianceRatio'});
        B=[B;r]; %#ok<AGROW>
    end
end
writetable(S,fullfile(out,'Sales_Calibration_Aggregate.csv'));
writetable(B,fullfile(out,'Sales_Calibration_BinAggregate.csv'));
fid=fopen(fullfile(out,'INTERPRETATION_NOTES.txt'),'w');
fprintf(fid,'US Regional Sales calibration. Results directory: %s\n',resultsDir);
fprintf(fid,'Number of splits: %d. %d models paired by SourceRow.\n',expectedSplits,numel(models));
fprintf(fid,'PTS hybrid zero probabilities are for the REFERENCE PTS conditional PMF, NOT the neural-adjusted variance.\n');
fprintf(fid,'PTS hybrid variance calibration uses the neural-corrected variance recorded in PredictedVariance.\n');
fprintf(fid,'Predicted-mean quintiles are defined separately for EACH model and split.\n');
fprintf(fid,'Zero outcomes may be absent from this Sales data; then zero-frequency calibration is limited.\n');
fprintf(fid,'Variance ratio compares squared prediction errors to fitted variances; includes mean prediction error.\n');
fprintf(fid,'20 overlapping splits are not 20 independent datasets.\n');
fclose(fid);
disp(S);
fprintf('Saved four calibration CSVs to: %s\n',out);
end
