function [A,B,C,meta]=sales_review_design(T,ia,iv,it,o)
% Reviewer 1 C6: training-only representation, no ordinal interpretation.
% Use top-K one-hot levels per ID + OTHER (rare/unseen categories).
% This is deliberately reduced-rank to make 110*20 PTS fits feasible.
continuous={'DiscountApplied','UnitPrice','UnitCost','DaysProcuredToOrder'};
if strcmpi(o.predictionSetting,'retrospective')
 continuous=[continuous {'DaysOrderToDelivery'}];
end
categorical={'ProductID','StoreID','SalesTeamID','SalesChannel','WarehouseCode'};
Z=[];desc={};warnings={};
for j=1:numel(continuous)
 nm=continuous{j};v=double(T.(nm));train=v(ia);good=train(isfinite(train));
 if isempty(good),error('No finite training values %s',nm);end
 med=median(good);v(~isfinite(v))=med;
 lim=prctile(v(ia),o.clipPercentiles);if lim(1)>=lim(2),lim=[min(v(ia)),max(v(ia))];end
 v=max(lim(1),min(lim(2),v));mu=mean(v(ia));sd=std(v(ia));if sd<1e-9,sd=1;end
 Z=[Z,(v-mu)/sd]; %#ok<AGROW>
 desc{end+1}=sprintf('%s numeric clipped and standardized on training',nm); %#ok<AGROW>
end
for j=1:numel(categorical)
 nm=categorical{j};labels=string(T.(nm));train=labels(ia);
 [levels,~,idx]=unique(train,'sorted');freq=accumarray(idx,1);
 [~,order]=sortrows([-freq(:), (1:numel(freq))']);
 kmax=o.maxCategories(j);keep=levels(order(1:min(kmax,numel(levels))));
 % k indicator columns + ONE other column. All levels including OTHER
 % are treated as categories, not ordered integers. No label from test y.
 block=zeros(height(T),numel(keep)+1);
 for k=1:numel(keep),block(:,k)=double(labels==keep(k));end
 block(:,end)=double(~ismember(labels,keep));
 Z=[Z,block]; %#ok<AGROW>
 desc{end+1}=sprintf('%s: %d frequent training levels + OTHER',nm,numel(keep)); %#ok<AGROW>
 warnings{end+1}=sprintf('%s: %d of %d training categories represented by OTHER', ...
  nm,numel(levels)-numel(keep),numel(levels)); %#ok<AGROW>
end
X=[ones(height(T),1),Z];
A=part(ia);B=part(iv);C=part(it);
meta=struct('columns',{desc},'categoricalCoarsening',{warnings}, ...
 'setting',o.predictionSetting,'p',size(X,2)-1, ...
 'trainOnlyEncoding',true,'postOrderDeliveryIncluded', ...
 strcmpi(o.predictionSetting,'retrospective'));
 function s=part(ix)
  s=struct('X',X(ix,:),'S',X(ix,:),'y',T.SalesResponse(ix), ...
           'e',ones(numel(ix),1),'index',T.SourceRow(ix));
 end
end
