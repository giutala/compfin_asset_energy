function testRealCurve()
%TESTREALCURVE Curve of Step 2 on the real data: quoted products repriced exactly, positive curve at t0.
%   Skipped (with a message) if results/step2_forwardCurve.mat is missing: run main.m first.
    file = fullfile(fileparts(mfilename('fullpath')), '..', 'results', 'step2_forwardCurve.mat');
    if ~exist(file, 'file')
        fprintf('      skipped: %s not found (run main.m)\n', file);
        return;
    end
    load(file, 'step2');
    if ~isfield(step2.prm, 't0')
        fprintf('      skipped: results/ was written by an older version of the code (run main.m)\n');
        return;
    end
    for c = {'DE', 'FR'}
        maxRes = max(step2.panels.(c{1}).maxRes, [], 'omitnan');
        assert(maxRes < 1e-8, '%s: max residual of the curve %.2e', c{1}, maxRes);
    end
    assert(all(isfinite(step2.F0(:)) & step2.F0(:) > 0), 'curve at t0 with missing or non-positive values');
end
