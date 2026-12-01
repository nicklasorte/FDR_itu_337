function results = run_all_tests()
%RUN_ALL_TESTS Run every class-based test in tests/; error if any fail.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(here), 'src'), here);
results = runtests(here);
disp(table(results));
if any([results.Failed])
    error('run_all_tests:fail', '%d test(s) failed.', nnz([results.Failed]));
end
end
