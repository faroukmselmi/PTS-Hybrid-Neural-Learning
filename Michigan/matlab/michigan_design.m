function [A,B,C,meta]=michigan_design(T,cols,ia,iv,it)
% Training-only winsorization, imputation, transformations and scaling.
ids=unique([ia(:);iv(:);it(:)]);[~,a]=ismember(ia,ids);
[~,b]=ismember(iv,ids);[~,c]=ismember(it,ids);U=T(ids,:);n=height(U);
X=ones(n,1);colsUsed={'Intercept'};features=struct('name',{},'transformation',{},'medianImpute',{},'trainClipLow',{},'trainClipHigh',{},'trainScale',{});
for j=1:numel(cols)
 v=U.(cols{j});if isnumeric(v),z=double(v);else,z=str2double(string(v));end
 tr=z(a);good=tr(isfinite(tr));
 med=median(good);if isempty(med)||~isfinite(med),med=0;end
 z(~isfinite(z))=med;
 % Consistent positive-scale covariates, with a training-defined transform.
 if all(good>=0)&&max(good)>10&&max(good)>5*max(median(good),.01)
  z=log1p(max(z,0));trans='log1p';
 else,trans='identity';end
 cent=median(z(a));q=prctile(z(a),[1 99]);lo=q(1);hi=q(2);
 if hi<=lo,lo=min(z(a));hi=max(z(a));end
 z=max(lo,min(hi,z));sc=std(z(a));if sc<1e-9,sc=1;end
 z=(z-mean(z(a)))/sc;
 X=[X,z];features=[features;struct('name',cols{j},'transformation',trans,'medianImpute',med,...
  'trainClipLow',lo,'trainClipHigh',hi,'trainScale',sc)]; %#ok<AGROW>
 colsUsed{end+1}=cols{j}; %#ok<AGROW>
end
% A parsimonious, prespecified nonlinear GLM benchmark.
S=X;
for j=2:min(size(X,2),5)
 for knot=[-.8 0 .8]
  S=[S,max(0,X(:,j)-knot)]; %#ok<AGROW>
 end
end
if size(X,2)>=4,S=[S,X(:,2).*X(:,3),X(:,2).*X(:,4)];end
A=part(a);B=part(b);C=part(c);
meta=struct('numericFeatures',features,'modelVariables',{colsUsed},'nGLM',size(X,2),...
 'nSpline',size(S,2),'testInformationUsed',false);
 function d=part(which)
  d=struct('X',sparse(X(which,:)),'S',sparse(S(which,:)),...
   'y',U.MichiganResponse(which),'e',ones(numel(which),1));
 end
end
