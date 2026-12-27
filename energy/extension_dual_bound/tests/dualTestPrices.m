function r = dualTestPrices(F, K, Vd, DF, Mtrain, Mlower, Mupper)
%DUALTESTPRICES Lower bound (LSMC rule of Step 5), dual upper bounds (LSMC and DP martingale) and DP for a synthetic swing.
%   Seeds 11, 12, 13 for training, lower-bound and upper-bound paths. Both sides, N = 1..D.
    Vd  = Vd(:);
    inc = [Vd(1); diff(Vd)];
    D   = numel(Vd);
    DF  = DF(:)';
    bf  = @(s) [ones(size(s)), s / F, (s / F).^2, (s / F).^3];
    payCall = @(s) max(s - K, 0);
    payPut  = @(s) max(K - s, 0);
    rng(11);
    Str = simulateSpotMonth(F, Vd, inc, Mtrain, true);
    Bc = swingLSMC(Str, payCall(Str), DF, D, bf);
    Bp = swingLSMC(Str, payPut(Str),  DF, D, bf);
    rng(12);
    Slow = simulateSpotMonth(F, Vd, inc, Mlower, true);
    r.lower = zeros(D, 1);  r.seLower = zeros(D, 1);
    for n = 1:D
        [lc, sc] = swingPolicyValue(Slow, payCall(Slow), DF, Bc, n, bf, 0);
        [lp, sp] = swingPolicyValue(Slow, payPut(Slow),  DF, Bp, n, bf, 0);
        r.lower(n)   = lc + lp;
        r.seLower(n) = sqrt(sc^2 + sp^2);
    end
    rng(13);
    Sup = simulateSpotMonth(F, Vd, inc, Mupper, true);
    [uc, suc] = swingDualUpperBound(Sup, F, payCall, DF, Vd, lsmcContinuation(Bc, bf), D, 64);
    [up, sup] = swingDualUpperBound(Sup, F, payPut,  DF, Vd, lsmcContinuation(Bp, bf), D, 64);
    r.upper   = uc + up;
    r.seUpper = sqrt(suc.^2 + sup.^2);
    [dpC, gC] = swingDP(F, K, Vd, inc, DF', D, 'call', 6001, 31);
    [dpP, gP] = swingDP(F, K, Vd, inc, DF', D, 'put',  6001, 31);
    r.dp = dpC(2:end) + dpP(2:end);
    % Dual bound with the martingale and policy of the DP value function.
    [ucD, sucD] = swingDualUpperBound(Sup, F, payCall, DF, Vd, dpContinuation(gC, F, 1), D, 64);
    [upD, supD] = swingDualUpperBound(Sup, F, payPut,  DF, Vd, dpContinuation(gP, F, 1), D, 64);
    r.upperDP   = ucD + upD;
    r.seUpperDP = sqrt(sucD.^2 + supD.^2);
end
