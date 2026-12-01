function [base,extra]=run_michigan_reviewer(mode)
% Run only the seven models for which original source is available.
if nargin<1,mode='quick';end
root=fileparts(fileparts(mfilename('fullpath')));
work=fullfile(root,'generated',char(mode));
if ~isfolder(work),mkdir(work);end
old=pwd;restore=onCleanup(@()cd(old));cd(work);
base=run_michigan_joint(mode);
extra=run_michigan_poisson_addon(mode);
assert(height(base)==5*numel(unique(base.Split)));
assert(height(extra)==2*numel(unique(extra.Split)));
assert(all(isfinite(base.MAE)&isfinite(base.DSS_Corrected)&isfinite(base.NegativeLogScore)));
assert(all(isfinite(extra.MAE)&isfinite(extra.DSS_Corrected)&isfinite(extra.NegativeLogScore)));
fprintf('Completed %d base and %d additional model rows.\n',height(base),height(extra));
end
