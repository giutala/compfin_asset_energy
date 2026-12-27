function testRealPCA()
%TESTREALPCA PCA of Step 3 on the real data: dt sigma sigma' with all the positive
%   factors gives back the estimated covariance, and sigma* is its first N columns.
%   Skipped (with a message) if results/step3_pca.mat is missing: run main.m first.
    file = fullfile(fileparts(mfilename('fullpath')), '..', 'results', 'step3_pca.mat');
    if ~exist(file, 'file')
        fprintf('      skipped: %s not found (run main.m)\n', file);
        return;
    end
    load(file, 'step3');
    if ~isfield(step3, 'qSens')
        fprintf('      skipped: results/ was written by an older version of the code (run main.m)\n');
        return;
    end
    lam  = step3.lambda;
    nPos = sum(lam > 0);
    sigAll = step3.V(:, 1:nPos) .* sqrt(lam(1:nPos))' / sqrt(step3.dt);
    if step3.prm.projectPSD
        relErr = norm(step3.dt * (sigAll * sigAll') - step3.S, 'fro') / norm(step3.S, 'fro');
        assert(relErr < 1e-10, 'dt sigma sigma'' differs from S by %.2e (relative)', relErr);
    end
    err = max(abs(step3.sigmaStar - sigAll(:, 1:step3.N)), [], 'all');
    assert(err < 1e-12, 'sigma* differs from the first N factors by %.2e', err);
end
