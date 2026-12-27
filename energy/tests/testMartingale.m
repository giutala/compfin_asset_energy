function testMartingale()
%TESTMARTINGALE Simulated forwards and spot are martingales with the model variances.
    rng(8);
    F0 = [86.9; 58];
    sigma = [0.35 0.10 0.05; 0.45 0.12 0.05; 0.30 -0.15 0.20; 0.40 -0.18 0.25];
    n  = 2e5;
    FT = simulateTerminalForwards(F0, sigma, [1 2; 3 4], [0.5; 0.25], n, true, 1e5);
    pairAvg = 0.5 * (FT(:, 1:n/2) + FT(:, n/2+1:end));
    z = (mean(FT, 2) - F0) ./ (std(pairAvg, 0, 2) / sqrt(n / 2));
    assert(all(abs(z) < 4), 'forwards: E[F(T)] differs from F(t0), z = %s', mat2str(z', 3));

    s = swingTestSetup();
    M = 2e5;
    S = simulateSpotMonth(s.F, s.Vd, s.inc, M, true);
    pairAvg = 0.5 * (S(1:M/2, :) + S(M/2+1:end, :));
    z = (mean(S, 1) - s.F) ./ (std(pairAvg, 0, 1) / sqrt(M / 2));
    assert(all(abs(z) < 4), 'spot: max |z| of E[S_d] = %.2f', max(abs(z)));
    relVar = max(abs(var(log(S / s.F), 0, 1)' ./ s.Vd - 1));
    assert(relVar < 0.03, 'spot: Var ln S differs from Vd by %.3f', relVar);
end
