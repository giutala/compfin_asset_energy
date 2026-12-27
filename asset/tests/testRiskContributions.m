function testRiskContributions()
%TESTRISKCONTRIBUTIONS Euler risk contributions and the ERC solver.
    rng(4);
    A = randn(4);
    Sigma = A*A'/10 + 0.01*eye(4);
    W = [0.25 0.1; 0.25 0.2; 0.25 0.3; 0.25 0.4];
    RRC = riskContributions(W, Sigma);
    assert(max(abs(sum(RRC, 1) - 1)) < 1e-14, 'risk contributions must sum to one');
    % with uncorrelated assets the unconstrained ERC is the inverse-volatility portfolio
    vol = [0.05; 0.10; 0.20; 0.15];
    S = diag(vol.^2);
    opts = optimoptions('fmincon', 'Display', 'off', 'Algorithm', 'sqp', ...
        'OptimalityTolerance', 1e-12, 'StepTolerance', 1e-14, 'ConstraintTolerance', 1e-12);
    [w, val] = ercWeights(S, ones(4,1)/4, [], [], zeros(4,1), ones(4,1), opts);
    wIV = (1./vol) / sum(1./vol);
    assert(max(abs(w - wIV)) < 1e-6 && val < 1e-12, 'ERC on a diagonal covariance must be inverse volatility');
    % a start that does not converge is reported as such: no weights, Inf objective
    opts1 = optimoptions(opts, 'MaxIterations', 1);
    [w1, v1] = ercWeights(S, [0.97; 0.01; 0.01; 0.01], [], [], zeros(4,1), ones(4,1), opts1);
    assert(isempty(w1) && isinf(v1), 'no converged start must give w = [] and Inf');
end
