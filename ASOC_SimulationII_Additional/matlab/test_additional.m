function test_additional()
% Quick structural and numerical checks, then one replication of each cell.
A=additional_sample(500,'A',.5,1,1234);B=additional_sample(1000,'A',.5,1,1234);
assert(isequal(A.X,B.X(1:500,:))&&isequal(A.y,B.y(1:500)));
Z=additional_oracle_design(A.X);b=[-1;-.5;.3;.8;1.3;.35;.25;.30];
[~,m,v]=pts_canonical(Z*b,.5,1);assert(max(abs(m-A.m))<1e-12&&max(abs(v-A.v))<1e-12);
o=sim2_settings('quick');S=additional_one(o,'A',.5,1,1,true,true);
assert(height(S)==18);
for nm=["FrozenBetaHybrid","AlternatingHybrid","PurePTSNeural"]
 a=S(S.Model==nm,:);b=S(S.Model==nm+"_MeanOnly",:);
 assert(all(abs(a{1,{'MAE_Y','MAE_m','RMSE_m','NLS'}}-b{1,{'MAE_Y','MAE_m','RMSE_m','NLS'}})<1e-12));
end
run_additional('smoke','all');
f=fullfile(fileparts(mfilename('fullpath')),'..','additional_results','smoke');
assert(numel(dir(fullfile(f,'*.mat')))==12,'Missing smoke checkpoints; inspect failures.');
assert(isempty(dir(fullfile(f,'*.FAILED.txt'))),'Smoke run contains failures.');
fprintf('Additional study smoke checks passed.\n');
end
