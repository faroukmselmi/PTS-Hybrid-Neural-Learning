function run_simulationI(mode)
if nargin<1,mode='quick';end
mode=lower(char(mode));
o=sim1_settings(mode);
outdir=fullfile(o.resultsDir,'SimulationI',mode);
if ~exist(outdir,'dir'),mkdir(outdir);end
for j=1:size(o.shapePairs,1)
 a=o.shapePairs(j,1);l=o.shapePairs(j,2);
 for k=1:numel(o.dgps)
  dgp=o.dgps{k};
  for r=1:o.R
   fn=fullfile(outdir,sprintf('SimulationI_%s_a%03d_l%05d_r%04d.mat',...
    dgp,round(100*a),round(10*l),r));
   if isfile(fn),continue;end
   try
    S=sim1_one(o,a,l,dgp,r);
    tmp=[fn '.tmp'];save(tmp,'S');movefile(tmp,fn,'f');
   catch ME
    fid=fopen([fn '.FAILED.txt'],'w');
    fprintf(fid,'%s\n',getReport(ME,'extended','hyperlinks','off'));fclose(fid);
    warning('Simulation I failed %s a=%g l=%g r=%d: %s',dgp,a,l,r,ME.message);
   end
   if r==1||mod(r,25)==0
    fprintf('Simulation I %s a=%g l=%g rep=%d/%d\n',dgp,a,l,r,o.R);
   end
  end
 end
end
sim_collect('SimulationI',outdir);
sim1_publication_tables(outdir);
% One replication cannot estimate Monte Carlo uncertainty.
if o.R>1,sim1_review_figures(outdir);end
C=readtable(fullfile(outdir,'SimulationI_Completion.csv'));
V=readtable(fullfile(outdir,'Estimator_Validity.csv'));
assert(height(C)==size(o.shapePairs,1)*numel(o.dgps) && all(C.Completed==o.R), ...
 'Incomplete run: inspect checkpoint failure logs.');
assert(height(V)==5*height(C) && all(V.ValidMAE==o.R & V.ValidDSS==o.R & V.ValidNLS==o.R), ...
 'Invalid estimator results: inspect Estimator_Validity.csv.');
fprintf('Completed %d configurations with %d replications each.\n',height(C),o.R);
end
