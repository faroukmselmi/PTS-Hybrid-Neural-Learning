function plot_saved_results()
% Regenerate the four figures without rerunning the Monte Carlo experiment.
root=fileparts(fileparts(mfilename('fullpath')));
p=fullfile(root,'generated_results','saved_figures');
if ~exist(p,'dir'),mkdir(p);end
names={'SimulationI_Detailed.csv','SimulationI_PairedMCIntervals.csv'};
for j=1:numel(names),copyfile(fullfile(root,'results',names{j}),fullfile(p,names{j}),'f');end
sim1_review_figures(p);
end
