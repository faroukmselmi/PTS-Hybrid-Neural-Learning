function A = review_all_saved_results()
% Review archived tables without fitting. Each reader has its own path.
root = fileparts(mfilename('fullpath'));
folders = {'Simulation_I','Simulation_II','Michigan','US_Regional_Sales','freMTPL2'};
readers = {'review_saved_results','review_saved_results','review_reported_comparison', ...
           'review_reported_comparison','review_saved_results'};
A = struct();
for k = 1:numel(folders)
    fprintf('\n=== %s ===\n',folders{k});
    A.(folders{k}) = read_one(fullfile(root,folders{k}),readers{k});
end
end

function T = read_one(folder,reader)
oldPath = path; oldFolder = pwd;
cleanup = onCleanup(@() restore_environment(oldPath,oldFolder)); %#ok<NASGU>
cd(folder);
addpath(fullfile(folder,'matlab'),'-begin');
clear review_saved_results review_reported_comparison
rehash;
assert(strcmp(which(reader),fullfile(folder,'matlab',[reader '.m'])), ...
    'Unexpected results reader on MATLAB path. Use a fresh MATLAB session.');
T = feval(reader);
clear review_saved_results review_reported_comparison
end

function restore_environment(oldPath,oldFolder)
cd(oldFolder);
path(oldPath);
end
