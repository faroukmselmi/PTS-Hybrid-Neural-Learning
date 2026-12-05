function o=sim2_settings(mode)
% Reconstructed settings: manuscript Section 5.2 and supplied manifest.
o=struct('R',500,'seed',260811,'nTrain',1000,'nValid',250,'nTest',500,...
 'epochs',90,'hidden',16,'batch',128,'learningRate',1e-3,'weightDecay',1e-5,...
 'patience',18,'varEpochs',55,'varPatience',12,'varBounds',[1 2 4],...
 'varLR',1e-3,'betaEvery',5,'betaRidge',1e-5,'minImprovement',1e-6,...
 'selectMetric','MAE_Y','resultsDir','reconstructed_runs');
o.scenarios={'A','B'};o.dgps={'PTS','Poisson','NB2'};o.shapePairs=[.2 20;.5 1;.8 5];
switch lower(mode)
 case 'final'
 case 'quick',o.R=1;o.epochs=2;o.varEpochs=2;
 case 'pilot',o.R=5;
 otherwise,error('Use quick, pilot or final.');
end
end
