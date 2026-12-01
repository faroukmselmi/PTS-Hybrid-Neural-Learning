function o=sim1_settings(mode)
% Fixed design for Simulation I. Reduced modes change replication count only.
if nargin<1,mode='quick';end
mode=lower(char(mode));
o=struct('mode',mode,'seed',260811,'R',500,'nTrain',1000,'nValid',0,'nTest',500,'nbK',2);
o.shapePairs=[.20 20;.50 1;.80 5];
o.dgps={'PTS','POISSON','NB2','PTS_LOG','NB2_PTSVAR_LOG'};
o.eulerGridN=16000;o.eulerRangeExpansion=6;
root=fileparts(fileparts(mfilename('fullpath')));
o.resultsDir=fullfile(root,'generated_results');
switch mode
 case 'quick',o.R=1;
 case 'pilot',o.R=5;
 case 'final'
 otherwise,error('Choose quick, pilot, or final');
end
end
