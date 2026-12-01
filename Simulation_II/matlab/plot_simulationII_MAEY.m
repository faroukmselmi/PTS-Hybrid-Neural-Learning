function plot_simulationII_MAEY(mode)
% Grayscale, vector-PDF paired comparisons for genuine PTS responses.
% Read the output of run_simulationII_final or quick/pilot.
if nargin<1,mode='final';end
o=sim2_settings(mode);
outdir=fullfile(fileparts(mfilename('fullpath')),'..',o.resultsDir,'SimulationII',mode);
f=fullfile(outdir,'SimulationII_PairedMCIntervals.csv');
assert(isfile(f),'First run run_simulationII_final (or quick/pilot).');
T=readtable(f);
for ss={'A','B'}
 scenario=ss{1};
 fig=figure('Color','w','Position',[100 100 720 810]);
 mets={'MAE_Y','DSS','NLS'};
 for j=1:3
  ax=subplot(3,1,j);hold(ax,'on');
  U=T(strcmp(string(T.Scenario),scenario) & strcmp(string(T.DGP),'PTS') & ...
   strcmp(string(T.Model),'FrozenBetaHybrid') & ...
   strcmp(string(T.Baseline),'PoissonNeural') & ...
   strcmp(string(T.Metric),mets{j}),:);
  assert(height(U)==3,'Expected three shape pairs for this figure.');
  [~,ix]=sort(U.Alpha);U=U(ix,:);
  x=(1:3)';d=U.MeanDifference;
  low=d-U.CI95Lower;hi=U.CI95Upper-d;
  errorbar(x,d,low,hi,'ko','MarkerFaceColor','k','LineStyle','none','LineWidth',1.1,'CapSize',6);
  plot([.6,3.4],[0,0],'k--','LineWidth',.9);
  xlim([.6,3.4]);set(gca,'XTick',1:3,'XTickLabel',{'(0.2,20)','(0.5,1)','(0.8,5)'},...
   'FontSize',11,'Box','off');
  ylabel(strrep(mets{j},'_','\_'),'Interpreter','tex');grid on;
  title(sprintf('(%c) Paired %s difference',char(96+j),strrep(mets{j},'_','\_')));
 end
 sgtitle(sprintf('Scenario %s: Frozen PTS Hybrid minus Poisson Neural, genuine PTS',scenario));
 annotation('textbox',[.12 .01 .8 .035],'String',...
 'Negative values favor PTS; bars are 95% paired Monte Carlo intervals.',...
 'EdgeColor','none','HorizontalAlignment','center','FontSize',10);
 print(fig,fullfile(outdir,sprintf('Fig_Scenario_%s_Paired_MAEY_DSS_NLS.pdf',scenario)),...
  '-dpdf','-painters','-bestfit');
 saveas(fig,fullfile(outdir,sprintf('Fig_Scenario_%s_Paired_MAEY_DSS_NLS.png',scenario)));
 close(fig);
end
end
