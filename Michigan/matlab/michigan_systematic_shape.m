function [selected,searchAudit]=michigan_systematic_shape(A,B,o,rep,outdir)
% Coarse-to-fine shape search: all fitting uses training only;
% exact full conditional PTS log score on validation only.
% Saves candidate state after EVERY fit so a restart can resume selection.
if ~exist(outdir,'dir'),mkdir(outdir);end
matfile=fullfile(outdir,sprintf('Split%02d_ShapeProgress.mat',rep));
if exist(matfile,'file')
 S=load(matfile,'rows','fitted','best');
 rows=S.rows;fitted=S.fitted;best=S.best;
else
 rows=table();fitted=struct('alpha',{},'lambda',{},'fit',{},'score',{});best=inf;
end
coarse=[];
for aa=o.coarseAlpha(:)'
 for ll=o.coarseLambda(:)'
  coarse=[coarse;aa,ll]; %#ok<AGROW>
 end
end
execute(coarse,'coarse');
[~,ix]=min([fitted.score]);
if isempty(ix)||~isfinite(fitted(ix).score)
 error('No finite coarse-grid PTS candidate. Check shape audit.');
end
ca=fitted(ix).alpha;cl=fitted(ix).lambda;
aGrid=min(.995,max(.005,ca+o.refAlphaOffsets(:)));
lGrid=cl*o.lambdaRefFactor.^o.refLambdaExponents(:);
fine=[];
for aa=unique(aGrid(:))'
 for ll=unique(lGrid(:))'
  if ll>0 && ll<=o.maxLambdaScreen
   fine=[fine;aa,ll]; %#ok<AGROW>
  end
 end
end
execute(fine,'refined');
[~,ix]=min([fitted.score]);
if o.expandBoundary && fitted(ix).lambda>=max(o.coarseLambda)*(1-1e-10)
  lnew=max(o.coarseLambda)*o.boundaryExpandFactor;
  if lnew<=o.maxLambdaScreen
   aa=fitted(ix).alpha;
   extra=[];
   for av=unique(min(.995,max(.005,aa+[-.05 0 .05])))
    extra=[extra;av,lnew]; %#ok<AGROW>
   end
   execute(extra,'boundary');
  end
end
[~,ix]=min([fitted.score]);
selected=fitted(ix);
if ~isfinite(selected.score),error('No valid shape candidate found');end
searchAudit=rows;
searchAudit.IsSelected=(abs(rows.Alpha-selected.alpha)<1e-10 & ...
 abs(rows.Lambda-selected.lambda)<1e-8);
writetable(searchAudit,fullfile(outdir,sprintf('Split%02d_ShapeAudit.csv',rep)));
fprintf('Selected split %d alpha=%.5g lambda=%.6g valNLL=%.6f; evaluated=%d, errors=%d\n',...
 rep,selected.alpha,selected.lambda,selected.score,height(rows),sum(~isfinite(rows.ValidationNLL)));

 function execute(pairs,stage)
 for kk=1:size(pairs,1)
  aa=pairs(kk,1);ll=pairs(kk,2);
  % Avoid duplicates from local refinement and completed checkpoints.
  seen=false;
  for jj=1:numel(fitted)
   if abs(fitted(jj).alpha-aa)<1e-11 && abs(log(fitted(jj).lambda/ll))<1e-11
    seen=true;break;
   end
  end
  if seen,continue;end
  score=Inf;fk=[];msg='';shrink=NaN; cap=NaN;
  try
   fk=michigan_pts_safe_fit(A,B,[],aa,ll,o);
   et=B.X*fk.beta;
   % Do not inspect test rows or test outcomes in shape selection.
   score=pts_validation_logscore_fast(B.y,et,aa,ll);
   if ~isfinite(score),score=Inf;msg='Nonfinite validation score';end
   shrink=fk.slopeShrink;cap=fk.meanCap;
  catch ME
   msg=ME.message;
  end
  fitted(end+1)=struct('alpha',aa,'lambda',ll,'fit',fk,'score',score); %#ok<AGROW>
  rr=table(rep,string(stage),aa,ll,score,shrink,cap,string(msg),...
   'VariableNames',{'Split','Stage','Alpha','Lambda','ValidationNLL',...
    'SlopeShrink','TrainingMeanCap','FailureReason'});
  rows=[rows;rr]; %#ok<AGROW>
  save(matfile,'rows','fitted','best','-v7');
  writetable(rows,fullfile(outdir,sprintf('Split%02d_ShapeProgress.csv',rep)));
  fprintf(' split %d %-8s alpha=%6.3f lambda=%9.3f NLL=%10.6f\n',rep,stage,aa,ll,score);
 end
 end
end
