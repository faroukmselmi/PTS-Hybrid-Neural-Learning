function test_simulationII()
% Smoke test, deliberately small epoch count; checks all designs and models.
o=sim2_settings('quick');
for s=1:numel(o.scenarios)
 for j=1:size(o.shapePairs,1)
  for k=1:numel(o.dgps)
   T=sim2_one(o,o.scenarios{s},o.shapePairs(j,1),o.shapePairs(j,2),o.dgps{k},1);
   assert(height(T)==9 && numel(unique(T.Model))==9);
   assert(all(isfinite(T.MAE_Y)&isfinite(T.DSS)&isfinite(T.NLS)));
  end
 end
end
fprintf('All 18 design smoke tests passed.\n');
end
