function testSwingMartingaleExact()
%TESTSWINGMARTINGALEEXACT Exact case: r = 0, spot martingale with constant volatility.
%   (S - K)^+ and (K - S)^+ of a martingale are submartingales, so each right
%   is best used as late as possible: with N rights the value is the sum of
%   the European options of the last N days, V(N) = sum_{d > D-N} C(d).
%   Grid of Step 5 (6001 points); absolute tolerance 0.02 EUR on values up
%   to about 140 EUR per side.
    D   = 30;
    inc = 0.02 * ones(D, 1);
    Vd  = cumsum(inc);
    F   = 50;  K = 50;  DF = ones(D, 1);
    call = swingDP(F, K, Vd, inc, DF, D, 'call', 6001, 31);
    put  = swingDP(F, K, Vd, inc, DF, D, 'put',  6001, 31);
    callE = blackPrice(F, K, Vd, DF, true);
    putE  = blackPrice(F, K, Vd, DF, false);
    for N = 1:D
        exactC = sum(callE(D-N+1:D));
        exactP = sum(putE(D-N+1:D));
        assert(abs(call(N + 1) - exactC) < 0.02, 'call N = %d: DP %.5f vs exact %.5f', N, call(N + 1), exactC);
        assert(abs(put(N + 1) - exactP) < 0.02, 'put N = %d: DP %.5f vs exact %.5f', N, put(N + 1), exactP);
    end
end
