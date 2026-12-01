function R=run_michigan_poisson_quick(filename)
if nargin<1,filename=fullfile(fileparts(fileparts(mfilename('fullpath'))),'data','Exercise_3.1_Michigan_Rural_Two-Lane_Highways_Dataset-2.xlsx');end
R=run_michigan_poisson_addon('quick',filename);
end
