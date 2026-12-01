function test_fremtpl2_reviewer()
run_fremtpl2('selftest');
root=fileparts(fileparts(mfilename('fullpath')));
assert(isfile(fullfile(root,'data','freMTPL2freq.csv')));
A=review_saved_results();assert(height(A)==9);
fprintf('All freMTPL2 reviewer smoke tests completed.\n');
end
