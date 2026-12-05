function run_additional(mode,whichStudy)
% Run smoke, pilot, or final; choose all, oracle, sensitivity.
if nargin<1,mode='smoke';end
if nargin<2,whichStudy='all';end
assert(ismember(string(mode),["smoke","pilot","final"]));assert(ismember(string(whichStudy),["all","oracle","sensitivity"]));
here=fileparts(mfilename('fullpath'));root=fullfile(here,'..','additional_results',mode);if ~exist(root,'dir'),mkdir(root);end
assert(exist('fmincon','file')==2 && exist('fitrtree','file')==2,'Optimization and Statistics toolboxes required.');
o=sim2_settings('final');Roracle=500;Rsens=100;
if strcmp(mode,'smoke'),Roracle=1;Rsens=1;o.epochs=2;o.varEpochs=2;elseif strcmp(mode,'pilot'),Roracle=5;Rsens=5;end
% Oracle includes all three shape pairs, width 16, n=1000.
% Sensitivity uses two scenarios, central pair, one-factor-at-a-time design.
% Shared A/central/reference cell is reused (same seed and configuration).
C=[];if ~strcmp(whichStudy,'sensitivity'),for j=1:3,C=[C;1,j,1000,16,Roracle];end,end
if ~strcmp(whichStudy,'oracle')
 for s=1:2
  for q=[500 16;1000 8;1000 16;1000 32;5000 16]'
   C=[C;s,2,q(1),q(2),Rsens];
  end
 end
end
[U,~,idx]=unique(C(:,1:4),'rows','stable');R=accumarray(idx,C(:,5),[],@max);C=[U,R];
sc={'A','B'};fid=fopen(fullfile(root,['manifest_' whichStudy '.txt']),'w');fprintf(fid,'Fresh reconstruction-based study\nMATLAB %s\n%s\nMode %s\n',version,computer,mode);fclose(fid);
for i=1:size(C,1)
 s=sc{C(i,1)};a=o.shapePairs(C(i,2),1);l=o.shapePairs(C(i,2),2);o.nTrain=C(i,3);o.hidden=C(i,4);oracle=strcmp(s,'A')&&o.nTrain==1000&&o.hidden==16;boost=(o.nTrain==1000&&o.hidden==16);
 for r=1:C(i,5)
  fn=fullfile(root,sprintf('%s_a%03d_l%04d_n%05d_h%02d_r%04d.mat',s,round(100*a),round(10*l),o.nTrain,o.hidden,r));
  if isfile(fn),continue;end
  try
   S=additional_one(o,s,a,l,r,oracle,boost);tmp=[fn '.tmp'];save(tmp,'S','-mat');movefile(tmp,fn,'f');if isfile([fn '.FAILED.txt']),delete([fn '.FAILED.txt']);end
  catch ME
   fid=fopen([fn '.FAILED.txt'],'w');fprintf(fid,'%s\n',getReport(ME,'extended','hyperlinks','off'));fclose(fid);warning('%s',ME.message);
  end
  if r==1||mod(r,10)==0,fprintf('%s a=%g l=%g n=%d h=%d %d/%d\n',s,a,l,o.nTrain,o.hidden,r,C(i,5));end
 end
end
collect_additional(mode);
end
