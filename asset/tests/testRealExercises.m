function testRealExercises()
%TESTREALEXERCISES Properties of the Exercise 1-3 results on the real data.
%   Each portfolio satisfies its mandate; the prior alone gives back the
%   reference (2c); each risk-based portfolio is best on the measure it
%   optimises (3a); re-optimising the GMV under stress lowers its volatility (3c).
%   Skipped (with a message) if the .mat files are missing: run main.m first.
    resDir = fullfile(fileparts(mfilename('fullpath')), '..', 'results');
    files = fullfile(resDir, {'ex1_meanvariance.mat', 'ex2_blacklitterman.mat', 'ex3_riskbased.mat'});
    if ~all(cellfun(@(f) exist(f, 'file') == 2, files))
        fprintf('      skipped: results of Exercises 1-3 not found (run main.m)\n');
        return;
    end
    load(files{1}, 'ex1');  load(files{2}, 'ex2');  load(files{3}, 'ex3');
    tol = 1e-6;
    G = ex1.G;
    % 1a / 1b mandates
    assert(all(ex1.W(:, 1:2) <= 0.30 + tol, 'all'), '1a cap');
    g = G * ex1.W(:, 3:4);
    assert(all(ex1.W(:, 3:4) <= 0.225 + tol, 'all') && all(g(1,:) >= 0.35 - tol & g(1,:) <= 0.60 + tol) && ...
        all(g(2,:) >= 0.15 - tol) && all(g(3,:) <= 0.30 + tol) && all(g(4,:) >= 0.10 - tol & g(4,:) <= 0.25 + tol), ...
        '1b mandate');
    % GMV below every frontier point
    assert(sqrt(ex1.W(:,1)' * ex1.Sigma * ex1.W(:,1)) <= min(ex1.frontier1a(:,1)) + 1e-8, 'GMV 1a not minimal');
    % 2c: the prior alone gives back the reference
    assert(max(abs(ex2.wPi - ex2.wRef)) < 1e-4, 'prior-only portfolio differs from the reference');
    % 3a: each rule is best on its own measure
    m = ex3.metrics_3a;
    assert(m.VolPct(1) <= min(m.VolPct) + 1e-8, 'GMV must have the lowest volatility');
    assert(m.DR(2) >= max(m.DR) - 1e-8, 'MDP must have the highest DR');
    assert(m.RBE(3) <= min(m.RBE) + 1e-12, 'ERC must have the lowest risk-budget error');
    % 3c: re-optimised GMV no riskier than the frozen one under the stress
    S = ex3.SigmaStress;
    assert(ex3.W_3c(:,1)' * S * ex3.W_3c(:,1) <= ex3.W_3a(:,1)' * S * ex3.W_3a(:,1) + 1e-12, '3c GMV');
end
