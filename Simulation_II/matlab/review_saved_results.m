function A=review_saved_results()
% Recompute the main aggregate table from the distributed final CSV.
here=fileparts(mfilename('fullpath'));
T=readtable(fullfile(here,'..','results','SimulationII_Detailed.csv'));
keys={'Scenario','DGP','Alpha','Lambda','Model'};
[G,~]=findgroups(T(:,keys));
assert(max(G)==162,'Expected 18 designs times nine models.');
for j=1:max(G)
 U=T(G==j,:);
 assert(height(U)==500 && numel(unique(U.Replication))==500, ...
  'Incomplete or duplicate replication/model rows.');
end
A=sim2_aggregate_r500(T);
disp(A(:,{'Scenario','DGP','Alpha','Lambda','Model','R','MeanMAE_Y','MeanDSS','MeanNLS'}));
end
