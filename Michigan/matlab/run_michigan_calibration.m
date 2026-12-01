function [S,B]=run_michigan_calibration(rootDir)
% Posthoc calibration for the 7-model Michigan comparison; no model fitting.
% INPUT: a folder containing the original five-model per-split Predictions.csv
% and Split##_ExtraPredictions.csv files from Poisson add-on. Recursive scan.
% Requires Michigan_SelectedShapes.csv (for alpha, lambda, NB2Size).
% OUTPUT: global summaries, 5 equal-count predicted-mean bins, pooled tables.
% MATLAB R2018b or later recommended (recursive dir wildcard, tables).
if nargin<1 || isempty(rootDir),rootDir=pwd;end
rootDir=char(rootDir); assert(isfolder(rootDir),'Folder does not exist: %s',rootDir);
shapeFile=fullfile(rootDir, ...
    'results_michigan_extended_final', ...
    'Michigan_SelectedShapes.csv');

assert(isfile(shapeFile), ...
    'Final Michigan_SelectedShapes.csv not found.');
shapes=readtable(shapeFile);
req={'Split','Alpha','Lambda','NB2Size'};
assert(all(ismember(req,shapes.Properties.VariableNames)), ...
    'Selected shapes file needs Split, Alpha, Lambda, NB2Size.');
allS=table();allB=table();
names={'PoissonGLM','NB2GLM','CanonicalPTSGLM','FrozenBetaHybrid','AlternatingHybrid'};
for split=1:20
    sr=find(shapes.Split==split);
    assert(numel(sr)==1,'Exactly one shape row expected for split %d.',split);
    aa=shapes.Alpha(sr);ll=shapes.Lambda(sr);kk=shapes.NB2Size(sr);
    extraPath=fullfile(rootDir, ...
    'results_michigan_poisson_addon_final', ...
    sprintf('Split%02d_ExtraPredictions.csv',split));

assert(isfile(extraPath), ...
    'Missing final predictions for split %d',split);
    E=readtable(extraPath);
    assert(all(ismember({'SourceRow','Observed','PoissonIntercept','PoissonNeural'},E.Properties.VariableNames)), ...
        'Missing fields in %s',extraPath);
    rows=E.SourceRow(:);y=E.Observed(:);
    assert(numel(unique(rows))==numel(rows),'Duplicate SourceRow in extra predictions.');
    for j=1:7
        if j<=5
            model=names{j};
            % The original five per-split files were written in pwd,
            % not necessarily under their results directory.
            pattern=sprintf('Michigan_*_Split%d_%s_Predictions.csv',split,model);
            % Use only predictions from the final 20-split experiment
% Select only final experiment predictions
pattern = sprintf('Michigan_final_Split%d_%s_Predictions.csv', ...
                  split, model);

predPath = fullfile(rootDir, pattern);

assert(isfile(predPath), ...
    'Missing final prediction file: %s', predPath);

predPath = fullfile(rootDir,pattern);

assert(isfile(predPath), ...
    'Missing final prediction file: %s',predPath);
            P=readtable(predPath);
            need={'SourceRow','Observed','PredictedMean','BaselineVariance','CorrectedVariance'};
            assert(all(ismember(need,P.Properties.VariableNames)), ...
               'Missing prediction columns in %s',predPath);
            [tf,ix]=ismember(rows,P.SourceRow);
            assert(all(tf)&&height(P)==numel(rows),'Missing or additional test rows: %s',predPath);
            assert(all(abs(y-P.Observed(ix))<1e-10),'Target mismatch: %s',predPath);
            mu=P.PredictedMean(ix); vb=P.BaselineVariance(ix); vc=P.CorrectedVariance(ix);
            switch model
                case 'PoissonGLM'
                    pzero=exp(-mu);v=mu; ptype="Poisson";
                case 'NB2GLM'
                    assert(isfinite(kk)&&kk>0,'Missing NB2Size for split %d.',split);
                    pzero=exp(-kk.*log1p(mu./kk));v=mu+mu.^2./kk;ptype="NB2";
                otherwise
                    % This is the PTS reference probability at the fitted mean;
                    % the neural variance adjustment does NOT define a new PMF.
                    pzero=pts_zero_from_mean(mu,aa,ll);v=vc;ptype="PTS reference";
            end
        else
            if j==6,model='PoissonIntercept';mu=E.PoissonIntercept;
            else,model='PoissonNeural';mu=E.PoissonNeural;end
            mu=mu(:);v=mu;pzero=exp(-mu);ptype="Poisson";
        end
        mu=mu(:);v=v(:);vb=mu;vc=v; %#ok<NASGU>
        assert(all(isfinite(mu)&mu>0)&all(isfinite(v)&v>0)& ...
               all(isfinite(pzero)&pzero>=0&pzero<=1), ...
               'Nonfinite predictions for split %d model %s',split,model);
        obs0=double(y==0);
        % Pearson >1 indicates residual dispersion beyond fitted variance.
        pearson=mean((y-mu).^2./v);
        errVar=mean((y-mu).^2);predVar=mean(v);
        row=table(split,string(model),numel(y),mean(obs0),mean(pzero), ...
              mean(pzero)-mean(obs0),mean(y),mean(mu), ...
              errVar,predVar,errVar/predVar,pearson,ptype, ...
              'VariableNames',{'Split','Model','NTest','ObservedZero', ...
              'PredictedZero','ZeroBiasPredMinusObs','ObservedMean', ...
              'PredictedMean','MeanSquaredResidual','MeanPredictedVariance', ...
              'SquaredResidualToVariance','MeanPearsonResidual','ZeroProbabilityType'});
        allS=[allS;row]; %#ok<AGROW>
        % Bins based on predicted mean ranks so no toolbox is needed.
        [~,order]=sort(mu);n=numel(y);bins=zeros(n,1);
        bins(order)=min(5,ceil((1:n)'*5/n));
        for b=1:5
            idx=(bins==b);nBin=sum(idx);if nBin==0,continue;end
            rb=table(split,string(model),b,nBin,mean(mu(idx)), ...
               mean(y(idx)),mean(obs0(idx)),mean(pzero(idx)), ...
               mean((y(idx)-mu(idx)).^2),mean(v(idx)), ...
               mean((y(idx)-mu(idx)).^2)/mean(v(idx)), ...
               'VariableNames',{'Split','Model','Bin','NBin','MeanPredictedMean', ...
               'MeanObservedCount','ObservedZero','PredictedZero', ...
               'MeanSquaredResidual','MeanPredictedVariance','VarianceRatio'});
            allB=[allB;rb]; %#ok<AGROW>
        end
    end
    fprintf('Completed calibration split %d / 20\n',split);
end
out=fullfile(fileparts(fileparts(mfilename('fullpath'))),'generated','calibration');
if ~exist(out,'dir'),mkdir(out);end
writetable(allS,fullfile(out,'Michigan_Calibration_BySplit.csv'));
writetable(allB,fullfile(out,'Michigan_Calibration_ByBin.csv'));
mods=unique(allS.Model,'stable');S=table();B=table();
for j=1:numel(mods)
    t=allS(allS.Model==mods(j),:);
    new=table(mods(j),height(t),mean(t.ObservedZero),mean(t.PredictedZero), ...
          mean(t.ZeroBiasPredMinusObs),mean(t.MeanSquaredResidual), ...
          mean(t.MeanPredictedVariance),mean(t.MeanPearsonResidual), ...
          'VariableNames',{'Model','NSplits','ObservedZero','PredictedZero', ...
          'ZeroBiasPredMinusObs','MeanSquaredResidual', ...
          'MeanPredictedVariance','MeanPearsonResidual'});
    S=[S;new]; %#ok<AGROW>
    for b=1:5
        z=allB(allB.Model==mods(j)&allB.Bin==b,:);
        newb=table(mods(j),b,mean(z.MeanPredictedMean), ...
           mean(z.MeanObservedCount),mean(z.ObservedZero), ...
           mean(z.PredictedZero),mean(z.MeanSquaredResidual), ...
           mean(z.MeanPredictedVariance), ...
           'VariableNames',{'Model','Bin','MeanPredictedMean', ...
           'MeanObservedCount','ObservedZero','PredictedZero', ...
           'MeanSquaredResidual','MeanPredictedVariance'});
        B=[B;newb]; %#ok<AGROW>
    end
end
writetable(S,fullfile(out,'Michigan_Calibration_Aggregate.csv'));
writetable(B,fullfile(out,'Michigan_Calibration_BinAggregate.csv'));
disp(S);
fprintf('\nSaved calibration files under %s\n',out);
end

function f=locateOne(root,pattern)
% Strict lookup: do not silently choose unrelated files if multiple match.
a=dir(fullfile(root,'**',pattern));
% dir('**') does not include root in some MATLAB versions.
b=dir(fullfile(root,pattern));
files={};
for k=1:numel(a), if ~a(k).isdir,files{end+1}=fullfile(a(k).folder,a(k).name);end,end %#ok<AGROW>
for k=1:numel(b), if ~b(k).isdir,files{end+1}=fullfile(b(k).folder,b(k).name);end,end %#ok<AGROW>
files=unique(files);
if isempty(files),error('Missing file matching %s under %s',pattern,root);end
if numel(files)>1
    error('Multiple matches for %s. Keep one version or choose a clean root folder:\n%s', ...
       pattern,strjoin(files,sprintf('\n')));
end
f=files{1};
end

function pzero=pts_zero_from_mean(mu,a,l)
% Numerically invert m = a*(1+l)^a*q*(1-q)^(a-1), where
% q = l*exp(eta)/(1+l). Exact PTS zero probability is
% p0 = exp((1+l)^a*((1-q)^a-1)). No neural variance correction here.
assert(a>0 && a<1 && l>0 && all(mu(:)>0));
c=a*exp(a*log1p(l));lo=zeros(size(mu));hi=(1-1e-14)*ones(size(mu));
for iteration=1:70
    q=(lo+hi)/2;
    % compare in log domain to avoid large intermediate powers
    logm=log(c)+log(max(q,realmin))+(a-1).*log1p(-q);
    low=(logm<log(mu));lo(low)=q(low);hi(~low)=q(~low);
end
q=(lo+hi)/2;
logp0=exp(a*log1p(l)).*expm1(a*log1p(-q));
pzero=exp(logp0);
end
