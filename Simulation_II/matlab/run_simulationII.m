function run_simulationII(mode)
if nargin<1,mode='quick';end
here=fileparts(mfilename('fullpath'));
assert(exist('sim2_settings','file')==2 && exist('sim2_one','file')==2);
o=sim2_settings(mode);
runTimer=tic;
outdir=fullfile(here,'..',o.resultsDir,'SimulationII',mode);
if ~exist(outdir,'dir'),mkdir(outdir);end
manifest=fullfile(outdir,'MATLAB_RunManifest.txt');
fid=fopen(manifest,'w');
if fid>=0
 fprintf(fid,'Source: reconstructed implementation; not the original run\n');
 fprintf(fid,'MATLAB version: %s\n',version);
 fprintf(fid,'Architecture: %s\n',computer);
 fprintf(fid,'Mode: %s\n',mode);
 fprintf(fid,'R per scenario x shape x DGP: %d\n',o.R);
 fprintf(fid,'Seed base: %d\n',o.seed);
 fprintf(fid,'Validation metric for mean-network selection: %s\n',o.selectMetric);
 fprintf(fid,'Primary test metric: MAE_Y; other: DSS/NLS\n');
 fprintf(fid,'Training sample: %d, Validation: %d, Test: %d\n',o.nTrain,o.nValid,o.nTest);
 fprintf(fid,'Epoch cap: %d, hidden width: %d, batch: %d\n',o.epochs,o.hidden,o.batch);
 fprintf(fid,'Shape pairs: \n');fprintf(fid,'alpha=%g lambda=%g\n',o.shapePairs');
 fclose(fid);
end
for s=1:numel(o.scenarios)
 scenario=o.scenarios{s};
 for j=1:size(o.shapePairs,1)
  a=o.shapePairs(j,1);l=o.shapePairs(j,2);
  for k=1:numel(o.dgps)
   dgp=o.dgps{k};
   for r=1:o.R
    fn=fullfile(outdir,sprintf('SimulationII_%s_%s_a%03d_l%05d_r%04d.mat',...
       scenario,dgp,round(100*a),round(10*l),r));
    if isfile(fn),continue;end
    try
     S=sim2_one(o,scenario,a,l,dgp,r);
     tmp=[fn '.tmp'];save(tmp,'S');movefile(tmp,fn,'f');
     if isfile([fn '.FAILED.txt']),delete([fn '.FAILED.txt']);end
    catch ME
     fid=fopen([fn '.FAILED.txt'],'w');
     fprintf(fid,'%s\n',getReport(ME,'extended','hyperlinks','off'));fclose(fid);
     warning('Simulation II failed %s %s a=%g l=%g r=%d: %s',...
       scenario,dgp,a,l,r,ME.message);
    end
    if r==1||mod(r,25)==0
     fprintf('Simulation II %s %s a=%g l=%g rep=%d/%d\n',...
       scenario,dgp,a,l,r,o.R);
    end
   end
  end
 end
end
sim_collect('SimulationII',outdir);
runSeconds=toc(runTimer);
fid=fopen(manifest,'a');if fid>=0,fprintf(fid,'Total elapsed seconds (this invocation): %.3f\n',runSeconds);fclose(fid);end
end
