function sim1_review_figures(outdir)
% Exactly four grayscale, journal-ready figures. PDF (vector) and PNG export.
% All uncertainty is computed over independent paired Monte Carlo replicates.
% Never show stale figures from a previous model specification.
file=fullfile(outdir,'SimulationI_Detailed.csv');
if ~isfile(file),error('Missing SimulationI_Detailed.csv');end
T=readtable(file,'TextType','string');
figDir=fullfile(outdir,'Figures');
if ~exist(figDir,'dir'),mkdir(figDir);end
P=fullfile(outdir,'SimulationI_PairedMCIntervals.csv');
R=readtable(P,'TextType','string');
shapes=[.2 20;.5 1;.8 5];
cn={'PTS','POISSON','NB2','PTS_LOG','NB2_PTSVAR_LOG'};
shortNames={'PTS can.','Poisson can.','NB2 can.','PTS log','NB2 matched'};
comp={'EulerCanonicalPTS','PTSTypeLogLinkQL','PoissonGLM','NB2GLM'};
cs=[.08 .38 .64 .82];  % black / gray, clearly differentiated
marks={'o','s','^','d'};

% FIGURE 1: Euler-vs-exact accuracy; paired MAE of true mean and psi error.
f=setupFigure([17 7]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile;
for j=1:3
 U=filterPaired(R,'PTS',shapes(j,:),'EulerCanonicalPTS','MAE_TrueMean');
 if isempty(U),continue;end
 errorbar(j,U.MeanDifference,U.MeanDifference-U.CI95Lower, ...
  U.CI95Upper-U.MeanDifference,'o','Color',[.10 .10 .10], ...
  'MarkerFaceColor',[.10 .10 .10],'LineWidth',1,'CapSize',8);
 hold on;
end
line([.6 3.4],[0 0],'LineStyle','--','Color',[.60 .60 .60]);
set(gca,'XTick',1:3,'XTickLabel',{'(0.2,20)','(0.5,1)','(0.8,5)'});
xlim([.6 3.4]);ylabel('Euler - exact: MAE of true mean');
title('(a) Paired mean-recovery differences');
nexttile;
for j=1:3
 U=T(T.DGP=="PTS" & T.Alpha==shapes(j,1) & T.Lambda==shapes(j,2) ...
   & T.Model=="EulerCanonicalPTS",:);
 U=U(isfinite(U.EulerMaxPsiError),:);
 if isempty(U),continue;end
 plot(j,mean(U.EulerMaxPsiError),'s','Color',[.15 .15 .15], ...
  'MarkerFaceColor',[.65 .65 .65],'MarkerSize',7);hold on;
end
set(gca,'XTick',1:3,'XTickLabel',{'(0.2,20)','(0.5,1)','(0.8,5)'});
xlim([.6 3.4]);ylabel('Max. inverse-link error');
title('(b) Euler approximation discrepancy');
styleAll(f);saveFig(f,figDir,'Fig1_Euler_accuracy');close(f);

% FIGURE 2: MAE_Y paired contrasts, all five DGPs x three shape settings.
f=setupFigure([19 8.2]);hold on;
for id=1:5
 for j=1:3
  ix=(id-1)*3+j;
  for h=1:4
   U=filterPaired(R,cn{id},shapes(j,:),comp{h},'MAE_Y');
   if isempty(U),continue;end
   xx=ix+(h-2.5)*.16;
   errorbar(xx,U.MeanDifference,U.MeanDifference-U.CI95Lower,...
    U.CI95Upper-U.MeanDifference,marks{h},'Color',cs(h)*[1 1 1],...
    'MarkerFaceColor',cs(h)*[1 1 1], 'MarkerSize',4,'CapSize',2,'LineWidth',.8);
  end
 end
end
line([.4 15.6],[0 0],'Color',[.42 .42 .42],'LineStyle','--');
for k=1:4,line([k*3+.5 k*3+.5],ylim,'Color',[.8 .8 .8]);end
set(gca,'XTick',1:15,'XTickLabel',repmat({'A','B','C'},1,5));
xlim([.4 15.6]);ylabel('Paired difference in test MAE (model - exact PTS)');
xlabel('Generating mechanism (three PTS parameter configurations in each block)');
title('Paired predictive MAE with 95% Monte Carlo intervals');
yl=ylim;for id=1:5
 text((id-1)*3+2,yl(2)-.04*diff(yl),shortNames{id}, ...
  'HorizontalAlignment','center','VerticalAlignment','top','FontSize',8);
end
% Legend entries tied to dummy marker proxies to avoid repeated handles.
pr=gobjects(4,1);for h=1:4
 pr(h)=plot(nan,nan,marks{h},'Color',cs(h)*[1 1 1],...
  'MarkerFaceColor',cs(h)*[1 1 1],'MarkerSize',5);
end
legend(pr,{'Euler PTS','PTS-type QL','Poisson GLM','NB2 GLM'},...
 'Location','southoutside','Orientation','horizontal','Box','off');
styleAll(f);saveFig(f,figDir,'Fig2_Paired_MAE');close(f);

% FIGURE 3: separate paired distributional diagnostics in log-mean settings.
f=setupFigure([16 7]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
ms={'DSS','NLS'};
for ixm=1:2
 nexttile;hold on;
 for id=4:5
  for j=1:3
   ix=(id-4)*3+j;
   for h=2:4
    U=filterPaired(R,cn{id},shapes(j,:),comp{h},ms{ixm});
    if isempty(U),continue;end
    xx=ix+(h-3)*.18;
    errorbar(xx,U.MeanDifference,U.MeanDifference-U.CI95Lower,...
     U.CI95Upper-U.MeanDifference,marks{h},'Color',cs(h)*[1 1 1],...
     'MarkerFaceColor',cs(h)*[1 1 1],'CapSize',3,'MarkerSize',5);
   end
  end
 end
 line([.6 6.4],[0 0],'LineStyle','--','Color',[.5 .5 .5]);
 line([3.5 3.5],ylim,'Color',[.75 .75 .75]);
 set(gca,'XTick',1:6,'XTickLabel',{'A','B','C','A','B','C'});
 xlim([.6 6.4]);ylabel(['Paired ',ms{ixm},' difference (model - exact PTS)']);
 if ixm==1,title('(a) Variance-sensitive score');else,title('(b) Reference negative log-score');end
 xlabel('PTS log mean                NB2 matched moments');
 if ixm==1
  hp=gobjects(3,1);
  for h=2:4
   hp(h-1)=plot(nan,nan,marks{h},'Color',cs(h)*[1 1 1],...
    'MarkerFaceColor',cs(h)*[1 1 1]);
  end
  legend(hp,{'PTS-type QL','Poisson GLM','NB2 GLM'},...
   'Location','best','Box','off');
 end
end
styleAll(f);saveFig(f,figDir,'Fig3_Paired_DSS_NLS');close(f);

% FIGURE 4: conditional variance calibration, high-dispersion shape.
% Binned Pearson ratios are computed on TEST data and are descriptive.
f=setupFigure([16 7]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
for id=4:5
 nexttile;hold on;
 nm={'ExactCanonicalPTS','PTSTypeLogLinkQL','NB2GLM'};
 for h=1:3
  U=T(T.DGP==string(cn{id}) & T.Alpha==.2 & T.Lambda==20 ...
      & T.Model==string(nm{h}),:);
  dat=nan(height(U),5);
  for q=1:5, dat(:,q)=U.(sprintf('VarianceRatioQ%d',q));end
  av=columnMeans(dat);ses=columnSE(dat);
  cc=[.15 .43 .68];ls={'-','--',':'};
  errorbar(1:5,av,1.96*ses,ls{h},'Color',cc(h)*[1 1 1], ...
    'Marker',marks{h},'MarkerSize',5,'LineWidth',1.2,'CapSize',4);
 end
 line([.8 5.2],[1 1],'LineStyle','--','Color',[.5 .5 .5]);
 xlim([.8 5.2]);set(gca,'XTick',1:5);xlabel('Predicted-mean quintile');
 ylabel('Observed squared residuals / predicted variance');
 if id==4,title('(a) Genuine PTS, log mean');else,title('(b) Moment-matched NB');end
 if id==4,legend({'Exact PTS','PTS-type QL','NB2 GLM'},'Location','best','Box','off');end
end
styleAll(f);saveFig(f,figDir,'Fig4_Variance_calibration');close(f);

fprintf('Simulation I: created four figures in %s\n',figDir);
end

function U=filterPaired(R,dgp,shape,model,metric)
U=R(R.DGP==string(dgp) & abs(R.Alpha-shape(1))<1e-10 & ...
 abs(R.Lambda-shape(2))<1e-10 & R.Model==string(model) & ...
 R.Baseline=="ExactCanonicalPTS" & R.Metric==string(metric) & ...
 isfinite(R.MeanDifference),:);
end
function f=setupFigure(sz)
f=figure('Color','w','Visible','off','Units','centimeters',...
 'Position',[2 2 sz],'PaperPositionMode','auto');
end
function styleAll(f)
a=findall(f,'Type','axes');
for i=1:numel(a)
 set(a(i),'FontName','Arial','FontSize',9,'Box','off',...
  'TickDir','out','LineWidth',.7,'XColor',[.15 .15 .15],...
  'YColor',[.15 .15 .15]);
end
end
function saveFig(f,p,nm)
pdf=fullfile(p,[nm,'.pdf']);png=fullfile(p,[nm,'.png']);
try
 exportgraphics(f,pdf,'ContentType','vector');
 exportgraphics(f,png,'Resolution',300);
catch
 set(f,'PaperPositionMode','auto');
 print(f,pdf,'-dpdf','-painters');
 print(f,png,'-dpng','-r300');
end
end
function y=columnMeans(x)
y=nan(1,size(x,2));
for j=1:size(x,2),v=x(isfinite(x(:,j)),j);if ~isempty(v),y(j)=mean(v);end,end
end
function y=columnSE(x)
y=nan(1,size(x,2));
for j=1:size(x,2),v=x(isfinite(x(:,j)),j);if numel(v)>1,y(j)=std(v)/sqrt(numel(v));end,end
end
