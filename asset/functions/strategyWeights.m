function W = strategyWeights(kappa, theta, Signal, SigmaStore, piStore, W_prior, G, nInit, ...
    c, tau, minEquity, lb, ub, options)
%STRATEGYWEIGHTS Exercise 4 weights: BL momentum views and Max Sharpe within group risk bands.
%
%   W = strategyWeights(kappa, theta, Signal, SigmaStore, piStore, W_prior, G, nInit, ...
%                       c, tau, minEquity, lb, ub, options)
%
%   At every decision date k > nInit:
%     views      P = I,  Q = pi + kappa sigma .* S,  Omega = c tau diag(P Sigma P')
%     posterior  (muBL, SigmaBL) from blPosterior
%     weights    max  w' muBL / sqrt(w' SigmaBL w)
%                s.t. 1'w = 1, lb <= w <= ub, Equity >= minEquity,
%                     (1-theta) r0_g <= RRC_g(w) <= (1+theta) r0_g  for each group g,
%     with RRC computed with Sigma and r0_g the risk share of group g in the
%     prior. Two starts (the prior and the previous weights); if neither
%     converges the prior is kept (it satisfies every constraint and band).
%   The initial dates hold Equal Weight. Weights below 1e-8 are set to zero,
%   the rows renormalised and the solver's ~1e-16 overshoot of the cap clipped.
%
%   Inputs : kappa view intensity; theta relative band width; Signal [nDates x N];
%            SigmaStore, piStore {nDates x 1} covariance and prior returns;
%            W_prior [nDates x N] ERC prior; G [nG x N] groups (row 1 = Equity);
%            nInit initial Equal Weight dates; c, tau BL parameters;
%            minEquity equity floor; lb, ub bounds; options fmincon options
%   Output : W [nDates x N] target weights at each decision date

    [nDates, N] = size(W_prior);
    W = nan(nDates, N);
    W(1:nInit,:) = 1/N;
    Aeq = ones(1,N);  beq = 1;
    G_equity = G(1,:);

    for k = nInit+1:nDates
        Sigma = SigmaStore{k};  piEq = piStore{k};
        w0 = W_prior(k,:)';  S = Signal(k,:)';
        assetVol = sqrt(diag(Sigma));
        rrcFunction = @(w) (w .* (Sigma*w)) / (w' * Sigma * w);

        P = eye(N);
        Q = piEq + kappa * assetVol .* S;
        Omega = c * tau * diag(diag(P * Sigma * P'));
        [muBL, SigmaBL] = blPosterior(piEq, Sigma, P, Q, Omega, tau);

        r0 = G * rrcFunction(w0);
        bands = @(w) deal([(1-theta)*r0 - G*rrcFunction(w); G*rrcFunction(w) - (1+theta)*r0], []);

        negSharpe = @(w) -(w' * muBL) / sqrt(w' * SigmaBL * w);
        starts = [w0, W(k-1,:)'];
        bestValue = Inf;
        for j = 1:size(starts,2)
            [wTry, valTry, flagTry] = fmincon(negSharpe, starts(:,j), -G_equity, -minEquity, ...
                Aeq, beq, lb, ub, bands, options);
            if flagTry > 0 && valTry < bestValue
                bestValue = valTry;  W(k,:) = wTry';
            end
        end
        if isinf(bestValue)
            warning('strategyWeights:noConvergence', ...
                'Max Sharpe with risk bands: no start converged at date %d, prior kept.', k);
            W(k,:) = w0';
        end
    end

    W(abs(W) <= 1e-8) = 0;
    W = W ./ sum(W, 2);
    W = min(W, ub');
end
