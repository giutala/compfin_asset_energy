function testDualBoundExact()
%TESTDUALBOUNDEXACT Exact case: r = 0, spot martingale with constant daily variance.
%   Each right is best used on the last days, so V(N) = sum of the Europeans
%   of the last N days (testSwingMartingaleExact). The LSMC lower bound and the dual
%   upper bound must bracket it. The gap between the bounds is large here (about
%   11-15%): the cubic regression is crude for an at-the-money strike.
    D  = 30;
    Vd = 0.02 * (1:D)';
    F  = 50;  K = 50;  DF = ones(D, 1);
    r = dualTestPrices(F, K, Vd, DF, 2e4, 2e4, 1000);
    callE = blackPrice(F, K, Vd, DF, true);
    putE  = blackPrice(F, K, Vd, DF, false);
    for N = 1:D
        exact = sum(callE(D-N+1:D)) + sum(putE(D-N+1:D));
        assert(r.lower(N) - 3 * r.seLower(N) <= exact, 'N = %d: lower %.4f above exact %.4f', N, r.lower(N), exact);
        assert(exact <= r.upper(N) + 3 * r.seUpper(N), 'N = %d: upper %.4f below exact %.4f', N, r.upper(N), exact);
        assert(r.upper(N) - r.lower(N) < 0.20 * exact, 'N = %d: gap %.4f above 20%% of %.4f', N, r.upper(N) - r.lower(N), exact);
    end
end
