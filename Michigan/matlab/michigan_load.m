function [T,meta]=michigan_load(file,o)
% Use the supplied source workbook or obtain it from the research site.
if ~exist(file,'file')
 error(['Michigan workbook not found: %s\nDownload Exercise 3.1 from ' ...
  'https://dlord.engr.tamu.edu/highway-safety-analytics-and-modeling/ ' ...
  'and save it in this folder (or pass a full path).'],file);
end
if ~isempty(o.sheet)
 T=readtable(file,'Sheet',o.sheet,'VariableNamingRule','preserve');
else
 try
  sh=sheetnames(file);
 catch
  [~,sh]=xlsfinfo(file);
 end
 if isempty(sh),sh={1};end
 found=false;
 for j=1:numel(sh)
  try
   TT=readtable(file,'Sheet',sh{j},'VariableNamingRule','preserve');
   if height(TT)>=10 && width(TT)>=2,T=TT;found=true;break;end
  catch
  end
 end
 if ~found,error('Could not find a data table in the workbook.');end
end
names=T.Properties.VariableNames;
fprintf('\nLoaded %d records and %d columns.\n',height(T),width(T));
for j=1:numel(names)
 fprintf(' %2d  %s\n',j,names{j});
end
% Candidate crash-count fields. Never silently use another crash outcome.
if ~isempty(o.targetColumn)
 idx=find(strcmpi(names,o.targetColumn),1);
 if isempty(idx),error('Configured targetColumn not found: %s',o.targetColumn);end
else
 scores=-inf(1,numel(names));
 for j=1:numel(names)
  nm=lower(regexprep(names{j},'[^a-zA-Z0-9]',''));
  if contains(nm,'crash')||contains(nm,'accident')||contains(nm,'collision')
   if contains(nm,'rate')||contains(nm,'predict')||contains(nm,'estimated')||contains(nm,'severity')
    continue;
   end
   z=asnumber(T.(names{j}));good=isfinite(z);
   if nnz(good)>=min(30,.7*height(T)) && all(z(good)>=0) && all(abs(z(good)-round(z(good)))<1e-9)
    scores(j)=1;
    if contains(nm,'total'),scores(j)=scores(j)+2;end
    if contains(nm,'number')||contains(nm,'count')||contains(nm,'frequency'),scores(j)=scores(j)+2;end
    if contains(nm,'fatal')||contains(nm,'injury')||contains(nm,'single'),scores(j)=scores(j)-1;end
   end
  end
 end
 [best,idx]=max(scores);
 if ~isfinite(best)
  error(['No unambiguous crash-count column detected. Open michigan_joint_settings.m '+ ...
   'and specify o.targetColumn using the exact column name printed above.']);
 end
 second=scores;second(idx)=-inf;
 if max(second)>=best
  fprintf('Ambiguous crash count columns; candidates:\n');
  for j=find(isfinite(scores)),fprintf('  %s\n',names{j});end
  error('Set o.targetColumn in michigan_joint_settings.m (do not select a target implicitly).');
 end
end
Y=asnumber(T.(names{idx}));
assert(all(isfinite(Y)|isnan(Y)),'Invalid response values.');
assert(all(Y(isfinite(Y))>=0 & Y(isfinite(Y))==floor(Y(isfinite(Y)))),'Target is not a count.');
keep=isfinite(Y);
T=T(keep,:);Y=Y(keep);T.MichiganResponse=Y;
% Predictor whitelist by roadway exposure/geometry/traffic signals.
selected={};
for j=1:numel(names)
 if j==idx,continue;end
 nm=lower(regexprep(names{j},'[^a-zA-Z0-9]',''));
 if any(strcmpi(names{j},o.forceExclude)),continue;end
 if contains(nm,'crash')||contains(nm,'accident')||contains(nm,'collision')|| ...
    contains(nm,'injury')||contains(nm,'fatal')||contains(nm,'severity')|| ...
    contains(nm,'segmentid')||strcmp(nm,'id')||contains(nm,'siteid')||contains(nm,'index')|| ...
    contains(nm,'predicted')||contains(nm,'response')||contains(nm,'year')
  continue;
 end
 named=contains(nm,'aadt')||contains(nm,'traffic')||contains(nm,'length')|| ...
  contains(nm,'lane')||contains(nm,'shoulder')||contains(nm,'speed')|| ...
  contains(nm,'curve')||contains(nm,'median')||contains(nm,'grade')|| ...
  contains(nm,'width')||contains(nm,'roadside')||contains(nm,'intersection')|| ...
  contains(nm,'access')||contains(nm,'truck')||contains(nm,'driveway')|| ...
  contains(nm,'pavement')||contains(nm,'surface')||contains(nm,'horizontal');
 if named || any(strcmpi(names{j},o.forceInclude))
  z=asnumber(T.(names{j}));
  if mean(isfinite(z))>.75 && numel(unique(z(isfinite(z))))>1
   selected{end+1}=names{j}; %#ok<AGROW>
  end
 end
end
if isempty(selected)
 error(['No safe roadway covariates were detected. Set o.forceInclude in '+ ...
  'michigan_joint_settings.m after inspecting the printed column names.']);
end
selected=selected(1:min(numel(selected),o.maxPredictors));
meta=struct('target',names{idx},'predictors',{selected},'excludedFromPredictors',{setdiff(names,selected)},...
 'source',file,'nOriginal',numel(keep),'nKept',height(T));
fprintf('Target: %s; count mean %.4f, variance %.4f, zero fraction %.3f, max %d.\n',...
 meta.target,mean(Y),var(Y),mean(Y==0),max(Y));
fprintf('Predictors (ROADWAY characteristics only): %s\n',strjoin(selected,', '));
if numel(Y)<160,warning('Small sample; neural model comparisons will be fragile.');end
end
function x=asnumber(v)
if isnumeric(v)||islogical(v),x=double(v);return;end
try,x=str2double(string(v));catch,x=nan(size(v));end
end
