function FT = simulateTerminalForwards(F0, sigmaStar, rows, dtSteps, nSim, antithetic, batch)
%SIMULATETERMINALFORWARDS Exact Monte Carlo of fixed-delivery forwards at a horizon (G&S eq. 9).
%
%   FT = simulateTerminalForwards(F0, sigmaStar, rows, dtSteps, nSim, antithetic, batch)
%
%   On each step s (a period in which product k keeps the same bucket and
%   hence the same loadings sigma*_{r_k(s), :}) the log-price evolves as
%
%       ln F_k <- ln F_k - 1/2 dt_s ||sigma*_{r_k(s)}||^2 + sqrt(dt_s) sigma*_{r_k(s)} Z_s
%
%   with Z_s ~ N(0, I_N) independent across steps (independent Brownian
%   increments). Since the volatility is constant on each step this is the
%   EXACT solution of G&S eq. (9): there is no discretisation error, only
%   Monte Carlo error. The -1/2 term makes every forward a martingale.
%
%   Inputs
%       F0         [K x 1] forward prices at t0
%       sigmaStar  [p x N] annualised loadings (Step 3)
%       rows       [K x nSteps] row of sigmaStar of product k during step s
%       dtSteps    [nSteps x 1] step lengths in years
%       nSim       number of scenarios (even if antithetic)
%       antithetic true -> antithetic variates: each Z is used with +Z and -Z
%                  (variance reduction for payoffs monotone in the shocks)
%       batch      scenarios generated at a time (memory control)
%   Output
%       FT         [K x nSim] simulated forward prices at the horizon
%
%   The caller sets the random seed (rng) for reproducibility.

    K = numel(F0);
    N = size(sigmaStar, 2);
    nSteps = numel(dtSteps);
    if antithetic
        nBase = nSim / 2;
        if nBase ~= round(nBase)
            error('simulateTerminalForwards:odd', 'nSim must be even with antithetic variates.');
        end
    else
        nBase = nSim;
    end

    % Deterministic drift (-1/2 integrated variance) and loadings per step.
    drift = zeros(K, 1);
    for s = 1:nSteps
        A = sigmaStar(rows(:, s), :);
        drift = drift - 0.5 * dtSteps(s) * sum(A.^2, 2);
    end

    X = zeros(K, nBase);                       % Gaussian part of the log-returns
    for i0 = 1:batch:nBase
        idx = i0:min(i0 + batch - 1, nBase);
        Xb  = zeros(K, numel(idx));
        for s = 1:nSteps
            A  = sigmaStar(rows(:, s), :);     % [K x N]
            Xb = Xb + sqrt(dtSteps(s)) * (A * randn(N, numel(idx)));
        end
        X(:, idx) = Xb;
    end
    if antithetic
        X = [X, -X];
    end
    FT = F0(:) .* exp(drift + X);
end
