function runAllTests()
%RUNALLTESTS Run every test*.m of the folder tests/ and print a summary.
%
%   runAllTests()
%
%   Each test is a function without inputs that throws an error (assert)
%   when a check fails. The tests use synthetic inputs with a known answer,
%   so they do not need the results of the steps and can be run on their own:
%       addpath('tests'); runAllTests
%   The function stops with an error if at least one test fails.

    testDir = fileparts(mfilename('fullpath'));
    addpath(testDir);
    addpath(fullfile(testDir, '..', 'functions'));
    files = dir(fullfile(testDir, 'test*.m'));
    nFail = 0;
    fprintf('==================== TESTS ====================\n');
    for k = 1:numel(files)
        name = files(k).name(1:end-2);
        try
            feval(name);
            fprintf('PASS  %s\n', name);
        catch err
            nFail = nFail + 1;
            fprintf('FAIL  %s: %s\n', name, err.message);
        end
    end
    fprintf('%d of %d tests passed.\n', numel(files) - nFail, numel(files));
    if nFail > 0
        error('runAllTests:failed', '%d test(s) failed.', nFail);
    end
end
