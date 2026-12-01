function [R,S]=run_fremtpl2(mode)
% Exposure-aware nine-model claim frequency comparison, no DL toolbox.
if nargin<1,mode='sample_final';end
mode=lower(char(mode));
if strcmp(mode,'selftest'),selftest();R=[];S=[];return;end
o=settings(mode);
root=fileparts(mfilename('fullpath')); addpath(root);
repo=fileparts(root);
T=readtable(fullfile(repo,'data','freMTPL2freq.csv'),'TextType','string');
assert(all(isfinite(T.Exposure)&T.Exposure>0));
assert(all(isfinite(T.ClaimNb)&T.ClaimNb>=0&T.ClaimNb==fix(T.ClaimNb)));
assert(numel(unique(T.IDpol))==height(T),'Expected unique policy IDs');
fprintf('Full data: n=%d, mean %.6f, variance %.6f, zero fraction %.6f, rate %.6f\n',height(T),mean(T.ClaimNb),var(T.ClaimNb),mean(T.ClaimNb==0),sum(T.ClaimNb)/sum(T.Exposure));
T.SourceRow=(1:height(T))';
if height(T)>o.maxRows
 rng(o.seed,'twister'); T=T(randperm(height(T),o.maxRows),:);
end
folder=fullfile(repo,'generated',['results_fremtpl2_' mode]);if ~exist(folder,'dir'),mkdir(folder);end
fprintf('Mode %s: %d policies, %d paired splits\n',mode,height(T),o.splits);
R=table();
for rep=1:o.splits
 checkpoint=fullfile(folder,sprintf('Split%02d_Completed.mat',rep));
 if exist(checkpoint,'file')
  D=load(checkpoint,'rows','savedOptions');assert(isequaln(D.savedOptions,o),'Settings changed: use a new results folder');R=[R;D.rows];fprintf('Reused completed split %d\n',rep);continue;
 end
 opt=o;opt.seed=o.seed+100*rep;
 [ia,iv,it]=sales_split(height(T),opt.seed);
 [A,B,C,desc]=design(T,ia,iv,it);
 fprintf('\nSplit %d: train %d, validation %d, test %d; %d inputs\n',rep,numel(A.y),numel(B.y),numel(C.y),size(A.X,2)-1);
 fid=fopen(fullfile(folder,sprintf('Split%02d_Preprocessing.txt',rep)),'w');fprintf(fid,'%s\n',desc{:});fclose(fid);
 % Fit exact exposure-offset Poisson and NB2 baselines.
 rate0=max(sum(A.y)/sum(A.e),1e-8); p=size(A.X,2);
 b0=[log(rate0);zeros(p-1,1)];
 bp=glmfit_local(A,'pois',NaN,NaN,NaN,Inf,b0);
 [bn,k]=nbfit(A,bp);
 % PTS shape selected on fixed training/validation subsamples; refit on ALL train rows.
 [a,l,bg,cap,audit]=shape(A,B,opt);
 writetable(audit,fullfile(folder,sprintf('Split%02d_ShapeAudit.csv',rep)));
 fprintf('Selected PTS alpha %.5g lambda %.5g; NB2 size %.5g\n',a,l,k);
 % Pure neural networks start from intercept-only reference.
 pn=nnfit(A,B,b0,'pois',NaN,NaN,NaN,Inf,opt,false);
 nn=nnfit(A,B,b0,'nb',k,NaN,NaN,Inf,opt,false);
 pt0=[min(invert(rate0,a,l),cap-1e-8);zeros(p-1,1)];
 pure=nnfit(A,B,pt0,'pts',NaN,a,l,cap,opt,false);
 frozen=nnfit(A,B,bg,'pts',NaN,a,l,cap,opt,false);
 alt=nnfit(A,B,bg,'pts',NaN,a,l,cap,opt,true);
 names=["InterceptOnlyPoisson","PoissonGLM","NB2GLM","CanonicalPTSGLM","PoissonNeural","NB2Neural","PurePTSNeural","FrozenBetaHybrid","AlternatingHybrid"];
 rows=table();
 for j=1:numel(names)
  label=names(j); ep=NaN;vep=NaN;aa=NaN;ll=NaN;kk=NaN;fit=[];
  switch j
   case 1, family='pois';beta=b0;
   case 2, family='pois';beta=bp;
   case 3, family='nb';beta=bn;kk=k;
   case 4, family='pts';beta=bg;aa=a;ll=l;
   case 5, family='pois';fit=pn;
   case 6, family='nb';fit=nn;kk=k;
   case 7, family='pts';fit=pure;aa=a;ll=l;
   case 8, family='pts';fit=frozen;aa=a;ll=l;
   case 9, family='pts';fit=alt;aa=a;ll=l;
  end
  if isempty(fit),eta=C.X*beta;else,eta=neteta(fit.net,fit.beta,C.X,family,cap);ep=fit.epoch;end
  [~,mu,v,lp,pzero]=dist(C,eta,family,kk,aa,ll,true);
  corrected=v;
  if j>=7
   etA=neteta(fit.net,fit.beta,A.X,family,cap);etB=neteta(fit.net,fit.beta,B.X,family,cap);
   [~,ma,va]=dist(A,etA,family,kk,aa,ll,false);[~,mb,vb]=dist(B,etB,family,kk,aa,ll,false);
   vf=pts_var_train(A,B,struct('m',ma,'v',va),struct('m',mb,'v',vb),aa,ll,opt);
   corrected=pts_var_predict(vf.net,C.X,mu,v,vf.bound);vep=vf.epoch;
  end
  assert(all(isfinite(mu)&mu>0&isfinite(v)&v>0&isfinite(corrected)&corrected>0&isfinite(lp)&isfinite(pzero)&pzero>=0&pzero<=1),'Nonfinite predictions');
  err=C.y-mu; mae=mean(abs(err));
  rawDSS=mean(log(v)+err.^2./v);dss=mean(log(corrected)+err.^2./corrected);
  nls=-mean(lp);pearson=mean(err.^2./corrected);
  row=table(rep,label,aa,ll,kk,mae,rawDSS,dss,nls,pearson,ep,vep,mean(C.y),mean(mu),sum(C.y)/sum(C.e),sum(mu)/sum(C.e),mean(C.y==0),mean(pzero), ...
   'VariableNames',{'Split','Model','Alpha','Lambda','NB2Size','MAE','DSS_Reference','DSS','NegativeLogScore','PearsonDispersion','MeanEpoch','VarianceEpoch','ObservedMean','PredictedMean','ObservedAnnualRate','PredictedAnnualRate','ObservedZeroFraction','PredictedZeroFraction'});
  rows=[rows;row]; %#ok<AGROW>
  P=table(C.index,C.y,mu,corrected,pzero,C.e,v,'VariableNames',{'SourceRow','Observed','PredictedMean','PredictedVariance','PredictedZeroProbability','Exposure','ReferenceVariance'});
  sales_reviewer_calibration(P,rep,char(label),folder);
  if o.savePredictions,writetable(P,fullfile(folder,sprintf('Split%02d_%s_Predictions.csv',rep,char(label))));end
  fprintf('%-22s MAE %.6f DSS %.6f NLS %.6f\n',char(label),mae,dss,nls);
 end
 savedOptions=o;save(checkpoint,'rows','savedOptions');
 R=[R;rows];writetable(R,fullfile(folder,'freMTPL2_Summary_Progress.csv'));
end
assert(height(R)==9*o.splits);S=sales_reviewer_aggregate(R);
writetable(R,fullfile(folder,'freMTPL2_Summary.csv'));
writetable(S,fullfile(folder,'freMTPL2_Aggregate.csv'));
writetable(sales_reviewer_paired(R),fullfile(folder,'freMTPL2_PairedDifferences.csv'));
% Descriptive variability, not independent-replication inference.
SD=groupsummary(R,'Model','std',{'MAE','DSS','NegativeLogScore','PearsonDispersion'});
writetable(SD,fullfile(folder,'freMTPL2_SD.csv'));disp(S);
end

function o=settings(mode)
o=struct('seed',20261125,'splits',20,'maxRows',Inf,'epochs',90,'patience',15,'batch',2048,'learningRate',.001,'weightDecay',1e-5,'minImprovement',1e-7,'varEpochs',40,'varPatience',10,'varBounds',[1 2 4],'varLR',.001,'shapeTrain',40000,'shapeValid',20000,'coarseAlpha',[.1 .3 .6 .9 .98],'coarseLambda',[.03 .3 3 30 300 3000],'savePredictions',false,'betaEvery',5,'mode',mode);
switch mode
 case 'quick',o.splits=1;o.maxRows=12000;o.epochs=5;o.varEpochs=4;o.patience=3;o.varPatience=3;o.batch=512;o.shapeTrain=6000;o.shapeValid=3000;o.coarseAlpha=[.3 .8];o.coarseLambda=[.1 3 100];o.varBounds=[2];o.savePredictions=true;
 case 'pilot',o.splits=3;o.maxRows=80000;o.epochs=25;o.varEpochs=15;o.batch=1024;o.shapeTrain=20000;o.shapeValid=10000;o.coarseAlpha=[.1 .5 .9 .98];o.coarseLambda=[.03 .3 3 30 300];o.savePredictions=true;
 case 'final' % entire dataset
 case 'sample_final',o.maxRows=100000;o.batch=1024;o.shapeTrain=40000;o.shapeValid=20000;o.savePredictions=true;
 otherwise,error('Use quick, pilot, final or sample_final');
end
end

function [A,B,C,desc]=design(T,ia,iv,it)
% Training-only numerical scaling and reference-coded nominal factors.
num={'VehPower','VehAge','DrivAge','BonusMalus','Density'};
cat={'VehBrand','VehGas','Area','Region'};Z=ones(height(T),1);desc={'Intercept; IDpol excluded; exposure is a known offset/scale, not an estimated input.'};
for j=1:numel(num)
 x=double(T.(num{j}));good=x(ia);good=good(isfinite(good));assert(~isempty(good));x(~isfinite(x))=median(good);
 if strcmp(num{j},'Density'),x=log1p(max(x,0));end
 lim=prctile(x(ia),[1 99]);x=max(lim(1),min(lim(2),x));s=std(x(ia));if s<1e-10,s=1;end
 x=(x-mean(x(ia)))/s;Z=[Z,x]; %#ok<AGROW>
 desc{end+1}=sprintf('%s: training median, 1/99 clipping and scaling; Density log1p',num{j}); %#ok<AGROW>
end
for j=1:numel(cat)
 x=string(T.(cat{j}));x(ismissing(x))="MISSING";levels=unique(x(ia),'sorted');
 desc{end+1}=sprintf('%s: reference/unseen %s; remaining %d levels indicators',cat{j},char(levels(1)),numel(levels)-1); %#ok<AGROW>
 for k=2:numel(levels),Z=[Z,double(x==levels(k))];end %#ok<AGROW>
end
bounds=max(1,max(abs(Z(ia,2:end)),[],1))';
A=part(ia);B=part(iv);C=part(it);
 function s=part(ix),s=struct('X',Z(ix,:),'y',double(T.ClaimNb(ix)),'e',double(T.Exposure(ix)),'index',T.SourceRow(ix),'bounds',bounds);end
end

function b=glmfit_local(D,family,k,a,l,cap,b)
% Fisher/Newton with backtracking; conservative box-domain safeguard PTS.
n=numel(D.y);X=D.X;ridge=1e-7;pen=[0;ones(size(X,2)-1,1)];
if strcmp(family,'pts'),b=constrain(b,D.bounds,cap);end
for iter=1:50
 eta=X*b;[loss,m,v]=dist(D,eta,family,k,a,l,false);
 if strcmp(family,'nb'),g=(m-D.y)./(1+m/k);w=m./(1+m/k);else,g=m-D.y;w=v;end
 obj=mean(loss)+.5*ridge*sum(pen.*b.^2);
 U=X'*g/n+ridge*pen.*b;H=X'*(w.*X)/n+diag(ridge*pen+1e-9);
 delta=-(H\U);if norm(delta)<1e-7*(1+norm(b)),break;end
 accept=false;
 for h=0:25
  t=b+2^-h*delta;if strcmp(family,'pts'),t=constrain(t,D.bounds,cap);end
  et=X*t;if strcmp(family,'pts')&&any(et>=cap),continue;end
  if ~strcmp(family,'pts')&&any(abs(et)>20),continue;end
  L=dist(D,et,family,k,a,l,false);val=mean(L)+.5*ridge*sum(pen.*t.^2);
  if isfinite(val)&&val<obj-1e-12,b=t;accept=true;break;end
 end
 if ~accept,break;end
end
end
function b=constrain(b,mx,cap)
% A rectangle containing all possible train-clipped numeric values and dummy inputs.
mx=max(mx(:),1);b(1)=min(b(1),cap-1e-7);
bd=sum(mx.*abs(b(2:end)));b(2:end)=b(2:end)*min(1,max(0,(cap-1e-7-b(1))/max(bd,realmin)));
end
function [b,k]=nbfit(A,b)
% Standard NB2: count mean e*exp(Xb), variance m+m^2/k.
k=1;
for it=1:10
 old=k;b=glmfit_local(A,'nb',k,NaN,NaN,Inf,b);
 eta=A.X*b; k=exp(fminbnd(@(t)nbobj(A,eta,exp(t)),log(.01),log(1e5),optimset('TolX',1e-4,'Display','off')));
 if abs(log(k/old))<1e-3,break;end
end
b=glmfit_local(A,'nb',k,NaN,NaN,Inf,b);
end
function f=nbobj(D,eta,k),L=dist(D,eta,'nb',k,NaN,NaN,false);f=mean(L);end

function [a,l,b,cap,audit]=shape(A,B,o)
rng(o.seed+333,'twister');U=subset(A,min(o.shapeTrain,numel(A.y)));V=subset(B,min(o.shapeValid,numel(B.y)));
rate=max(sum(U.y)/sum(U.e),1e-8);best=Inf;a=NaN;l=NaN;audit=table();
for aa=o.coarseAlpha,for ll=o.coarseLambda,check(aa,ll,'coarse');end,end
assert(isfinite(best),'No valid PTS candidate');ca=a;cl=l;
for aa=unique(max(.01,min(.995,ca+[-.05 0 .05])))
 for ll=unique(max(.003,min(5000,cl*[.5 1 2])))
  if ~any(abs(audit.Alpha-aa)<1e-10&abs(audit.Lambda-ll)<1e-10),check(aa,ll,'refined');end
 end
end
rate=max(sum(A.y)/sum(A.e),1e-8);cap=ratecap(rate,a,l);base=[min(invert(rate,a,l),cap-1e-7);zeros(size(A.X,2)-1,1)];
b=glmfit_local(A,'pts',NaN,a,l,cap,base);audit.Selected=abs(audit.Alpha-a)<1e-10&abs(audit.Lambda-l)<1e-10;
 function check(aa,ll,stage)
  cp=ratecap(rate,aa,ll);bb=[min(invert(rate,aa,ll),cp-1e-7);zeros(size(U.X,2)-1,1)];sc=Inf;msg="";
  try
   bb=glmfit_local(U,'pts',NaN,aa,ll,cp,bb);[~,~,~,lp]=dist(V,V.X*bb,'pts',NaN,aa,ll,true);sc=-mean(lp);
   if ~isfinite(sc),sc=Inf;end
  catch ME,msg=string(ME.message);end
  audit=[audit;table(aa,ll,string(stage),sc,msg,'VariableNames',{'Alpha','Lambda','Stage','ValidationNLS','Failure'})];
  if sc<best,best=sc;a=aa;l=ll;end
  fprintf(' shape %-7s a %.4f l %.5g NLS %.7f\n',stage,aa,ll,sc);
 end
end
function S=subset(D,n),ix=randperm(numel(D.y),n);S=take(D,ix);end
function S=take(D,ix),S=struct('X',D.X(ix,:),'y',D.y(ix),'e',D.e(ix),'index',D.index(ix),'bounds',D.bounds);end
function c=ratecap(rate,a,l),c=min(invert(max(3,10*rate),a,l),log1p(1/l)-1e-9);end
function t=invert(m,a,l)
lo=-60;hi=log1p(1/l)-1e-11;
for j=1:100,t=(lo+hi)/2;[~,v]=canon(t,a,l);if v<m,lo=t;else,hi=t;end,end
t=(lo+hi)/2;
end
function [K,m,v,u]=canon(t,a,l)
u=1-l*expm1(t);assert(all(u>0&isfinite(u)),'PTS domain violation');
K=-expm1(a*log(u));m=a*l*exp(t).*u.^(a-1);v=m.*(1+(1-a)*l*exp(t)./u);
end
function [L,m,v,lp,p0]=dist(D,eta,family,k,a,l,full)
% e is known exposure: PTS log PGF=e*[K(eta+log z)-K(eta)].
y=D.y;e=D.e;lp=[];p0=[];
switch family
 case 'pois'
  eta=max(-30,min(20,eta));m=e.*exp(eta);v=m;L=m-y.*(log(e)+eta);
  if full,lp=-L-gammaln(y+1);p0=exp(-m);end
 case 'nb'
  eta=max(-30,min(20,eta));m=e.*exp(eta);v=m+m.^2/k;
  % log1p formulation avoids cancellation in the size term.
  lp=gammaln(y+k)-gammaln(k)-gammaln(y+1)-k*log1p(m/k)+y.*(log(m)-log(k+m));L=-lp;
  if full,p0=exp(-k*log1p(m/k));end
 case 'pts'
  [K,r,w,u]=canon(eta,a,l);m=e.*r;v=e.*w;L=e.*K-y.*eta;
  if full
   q=l*exp(eta)/(1+l);B=(1+l)^a;
   % exposure-scaled exact PGF coefficients. Max claim count is 16 in supplied data.
   lp0=e.*B.*expm1(a*log1p(-q));p0=exp(lp0);M=max(y);N=numel(y);b=zeros(N,M+1);b(:,1)=1;
   if M>0
    A=zeros(N,M);aj=e.*(B*a*q);
    for j=1:M,if j>1,aj=aj.*q*(j-1-a)/j;end,A(:,j)=aj;end
    for h=1:M,s=zeros(N,1);for j=1:h,s=s+j*A(:,j).*b(:,h-j+1);end,b(:,h+1)=s/h;end
   end
   lp=lp0+log(max(b(sub2ind(size(b),(1:N)',y+1)),realmin));
  end
 otherwise,error('Invalid family');
end
v=max(v,1e-12);
end

function [eta,der,scale,h1,h2]=neteta(net,b,X,family,cap)
[raw,h1,h2]=pts_net_raw(net,X);base=X*b;
if strcmp(family,'pts')
 d=cap-base;assert(all(d>0),'PTS baseline domain violation');
 scale=pts_softplus(-raw)/log(2);eta=cap-d.*scale;
 der=d.*(1./(1+exp(max(-700,min(700,raw)))))/log(2);
else
 raweta=base+raw;eta=max(-30,min(20,raweta));der=double(raweta>-30&raweta<20);scale=ones(size(eta));
end
end
function fit=nnfit(A,B,b,family,k,a,l,cap,o,alternate)
% Shared architecture, optimizer and validation NLL criterion (PTS canonical
% loss differs from exact NLL by a term independent of the predictor).
net=pts_init_hybrid(size(A.X,2)-1,o.seed+902);par={'W1','b1','W2','b2','v','bout'};M=net;S=net;
for j=1:numel(par),key=par{j};M.(key)=zeros(size(net.(key)));S.(key)=M.(key);end
step=0;bad=0;best=Inf;fit=[];
for ep=0:o.epochs
 if ep>0
  rng(o.seed+7000+ep,'twister');ids=randperm(numel(A.y));
  for st=1:o.batch:numel(ids)
   ix=ids(st:min(numel(ids),st+o.batch-1));D=take(A,ix);
   [eta,der,~,h1,h2]=neteta(net,b,D.X,family,cap);
   [~,m]=dist(D,eta,family,k,a,l,false);
   dl=m-D.y;if strcmp(family,'nb'),dl=dl./(1+m/k);end
   dl=dl.*der/numel(ix);
   g=net;g.v=h2'*dl+o.weightDecay*net.v;g.bout=sum(dl);
   dz2=(dl*net.v').*(1-h2.^2);g.W2=h1'*dz2+o.weightDecay*net.W2;g.b2=sum(dz2,1)';
   dz1=(dz2*net.W2').*(1-h1.^2);g.W1=D.X(:,2:end)'*dz1+o.weightDecay*net.W1;g.b1=sum(dz1,1)';
   gn=0;for j=1:numel(par),q=g.(par{j});gn=gn+sum(q(:).^2);end
   clip=max(1,sqrt(gn)/5);step=step+1;
   for j=1:numel(par)
    key=par{j};q=g.(key)/clip;M.(key)=.9*M.(key)+.1*q;S.(key)=.999*S.(key)+.001*q.^2;
    net.(key)=net.(key)-o.learningRate*(M.(key)/(1-.9^step))./(sqrt(S.(key)/(1-.999^step))+1e-8);
   end
  end
  if alternate&&mod(ep,o.betaEvery)==0,b=altstep(A,b,net,a,l,cap);end
 end
 eta=neteta(net,b,B.X,family,cap);L=dist(B,eta,family,k,a,l,false);score=mean(L);
 if isfinite(score)&&score<best-o.minImprovement
  best=score;fit=struct('net',net,'beta',b,'epoch',ep,'validationLoss',best);bad=0;
 else,bad=bad+1;end
 if bad>=o.patience,break;end
end
assert(~isempty(fit),'Neural fit failed');
end
function b=altstep(A,b,net,a,l,cap)
[eta,~,scale]=neteta(net,b,A.X,'pts',cap);[L,m,v]=dist(A,eta,'pts',NaN,a,l,false);n=numel(A.y);X=A.X;
pen=[0;ones(size(X,2)-1,1)];ridge=1e-5;
g=X'*((m-A.y).*scale)/n+ridge*pen.*b;
H=X'*((v.*scale.^2).*X)/n+diag(ridge*pen+1e-8);d=-(H\g);obj=mean(L)+.5*ridge*sum(pen.*b.^2);
for j=0:22
 t=constrain(b+2^-j*d,A.bounds,cap);et=neteta(net,t,X,'pts',cap);loss=dist(A,et,'pts',NaN,a,l,false);
 val=mean(loss)+.5*ridge*sum(pen.*t.^2);if isfinite(val)&&val<obj,b=t;return;end
end
end

function selftest()
% Verify derivatives, exposure scaling, PMF normalization and network gradient.
a=.4;l=2;eta=-2;e=.37;h=1e-5;
[K,m,v]=canon(eta,a,l);[kp,mp]=canon(eta+h,a,l);[km,mm]=canon(eta-h,a,l);
assert(abs((kp-km)/(2*h)-m)<1e-7);assert(abs((mp-mm)/(2*h)-v)<1e-7);
D=struct('y',(0:100)','e',e*ones(101,1));[~,mu,var,lp,p0]=dist(D,eta*ones(101,1),'pts',NaN,a,l,true);
p=exp(lp);assert(abs(sum(p)-1)<1e-10);assert(abs(sum(D.y.*p)-e*m)<1e-9);
assert(abs(sum((D.y-e*m).^2.*p)-e*v)<1e-9);assert(abs(p(1)-p0(1))<1e-12);
assert(abs(mu(1)-e*m)<1e-12&&abs(var(1)-e*v)<1e-12);
for f={'pois','nb','pts'}
 fam=f{1};D=struct('y',[0;1;2],'e',[.1;.4;1.2]);t=[-2;-1.5;-1];k=.7;
 [~,m]=dist(D,t,fam,k,a,l,false);L1=dist(D,t+h,fam,k,a,l,false);L2=dist(D,t-h,fam,k,a,l,false);
 g=m-D.y;if strcmp(fam,'nb'),g=g./(1+m/k);end
 assert(max(abs((L1-L2)/(2*h)-g))<1e-7);
end
fprintf('Exposure-aware cumulant, PMF, and likelihood-gradient checks passed.\n');
end
