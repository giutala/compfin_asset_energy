function runDualBoundTests()
%RUNDUALBOUNDTESTS Run the tests of the dual upper bound extension.
%
%   runDualBoundTests()
%
%   Kept apart from tests/runAllTests.m because the extension is optional.
%   From the project folder:
%       addpath('extension_dual_bound/tests'); runDualBoundTests
%   (main.m calls it when runExtension = true). Stops with an error if a
%   test fails.

    testDir = fileparts(mfilename('fullpath'));
    addpath(testDir);
    addpath(fullfile(testDir, '..'));
    addpath(fullfile(testDir, '..', '..', 'functions'));
    files = dir(fullfile(testDir, 'test*.m'));
    nFail = 0;
    fprintf('==================== TESTS: DUAL UPPER BOUND ====================\n');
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
        error('runDualBoundTests:failed', '%d test(s) failed.', nFail);
    end
end
