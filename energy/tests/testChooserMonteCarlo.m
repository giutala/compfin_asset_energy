function testChooserMonteCarlo()
%TESTCHOOSERMONTECARLO Margrabe vs exact Monte Carlo, and Monte Carlo error ~ n^(-1/2).
    F0 = [86.9; 58];
    sigma = [0.35 0.10 0.05; 0.45 0.12 0.05; 0.30 -0.15 0.20; 0.40 -0.18 0.25];
    rows = [1 2; 3 4];
    dtSteps = [0.5; 0.25];
    DF = 0.975;
    C = integratedCov(sigma, rows, dtSteps);
    exact = margrabeChooser(F0(1), F0(2), sqrt(C(1, 1) + C(2, 2) - 2 * C(1, 2)), DF);

    % Margrabe vs Monte Carlo (antithetic, standard error from the pairs)
    rng(5);
    n  = 4e5;
    FT = simulateTerminalForwards(F0, sigma, rows, dtSteps, n, true, 1e5);
    pay = DF * max(FT(1, :), FT(2, :))';
    se  = std(0.5 * (pay(1:n/2) + pay(n/2+1:end))) / sqrt(n / 2);
    z   = (mean(pay) - exact) / se;
    assert(abs(z) < 4, 'Monte Carlo %.4f vs Margrabe %.4f: z = %.2f', mean(pay), exact, z);

    % convergence: root mean square error over replications ~ n^(-1/2)
    nList = [1e3 4e3 1.6e4 6.4e4];
    nRep  = 40;
    rmse  = zeros(size(nList));
    for k = 1:numel(nList)
        err = zeros(nRep, 1);
        for r = 1:nRep
            rng(100 * k + r);
            FT = simulateTerminalForwards(F0, sigma, rows, dtSteps, nList(k), false, 1e5);
            err(r) = mean(DF * max(FT(1, :), FT(2, :))) - exact;
        end
        rmse(k) = sqrt(mean(err.^2));
    end
    c = polyfit(log(nList), log(rmse), 1);
    assert(c(1) > -0.65 && c(1) < -0.35, 'Monte Carlo error decays as n^%.3f, expected n^-0.5', c(1));
end
