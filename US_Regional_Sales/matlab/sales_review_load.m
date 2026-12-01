function [T,meta]=sales_review_load(csvfile,o)
% Reviewer 1 C6: retain raw categorical labels rather than ordinal IDs.
% Reviewer 1 C6: distinguish retrospective from order-time prediction.
if nargin<1 || isempty(csvfile), csvfile='US_Regional_Sales_Data.csv'; end
if ~exist(csvfile,'file'),error('Missing CSV: %s',csvfile);end
opt=detectImportOptions(csvfile,'VariableNamingRule','preserve');
for nm={'OrderDate','ProcuredDate','DeliveryDate'}
 opt=setvartype(opt,nm{1},'string');
end
D=readtable(csvfile,opt);
y=double(D.('Order Quantity'));
assert(all(isfinite(y)&y>=0&y==floor(y)),'Response must be count');
T=table();
T.DiscountApplied=double(D.('Discount Applied'));
T.UnitPrice=sales_money(D.('Unit Price'));
T.UnitCost=sales_money(D.('Unit Cost'));
T.ProductID=string(D.('_ProductID'));
T.StoreID=string(D.('_StoreID'));
T.SalesTeamID=string(D.('_SalesTeamID'));
T.SalesChannel=string(D.('Sales Channel'));
T.WarehouseCode=string(D.('WarehouseCode'));
T.DaysOrderToDelivery=days(sales_dayfirst(D.('DeliveryDate'))-sales_dayfirst(D.('OrderDate')));
T.DaysProcuredToOrder=days(sales_dayfirst(D.('OrderDate'))-sales_dayfirst(D.('ProcuredDate')));
T.SalesResponse=y;
T.SourceRow=(1:numel(y))';
meta=struct('n',numel(y),'setting',o.predictionSetting,'response','Order Quantity');
if strcmpi(o.predictionSetting,'retrospective')
 warning('Retrospective setting includes delivery date, which is not available at order time.');
else
 fprintf('Order-time setting: excluded DaysOrderToDelivery.\n');
end
fprintf('Sales rows %d; mean %.4f; variance %.4f\n',height(T),mean(y),var(y));
end
function x=sales_money(raw)
x=str2double(regexprep(string(raw),'[^0-9.\-]',''));
end
function dt=sales_dayfirst(raw)
s=string(raw);dt=NaT(numel(s),1);
for k=1:numel(s)
 t=regexp(char(s(k)),'^(\d{1,2})/(\d{1,2})/(\d{2}|\d{4})$','tokens','once');
 if isempty(t),error('Invalid day-first date row %d',k);end
 d=str2double(t{1});m=str2double(t{2});yy=str2double(t{3});
 if yy<100,yy=2000+yy;end
 dt(k)=datetime(yy,m,d);
 if day(dt(k))~=d||month(dt(k))~=m,error('Invalid date row %d',k);end
end
end
