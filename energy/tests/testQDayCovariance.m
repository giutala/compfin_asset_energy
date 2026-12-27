function testQDayCovariance()
%TESTQDAYCOVARIANCE Overlapping q-day returns, q-day covariance / q and nearest PSD matrix.
    % overlapping sums, invalid when one daily return is missing
    X  = [1 2; 3 4; 5 6; 7 8];
    X(2, 1) = NaN;
    Xq = overlappingReturns(X, 2);
    expected = [NaN 6; NaN 10; 12 14];
    assert(isequaln(Xq, expected), 'overlappingReturns: wrong sums or NaN handling');

    % q = 1 is the daily pairwise covariance; with i.i.d. returns S(q)/q estimates it
    rng(3);
    n = 20000;
    L = [0.02 0; 0.012 0.016];
    Sigma = L * L';
    R = randn(n, 2) * L';
    R(rand(n, 2) < 0.05) = NaN;
    S1 = qDayCovariance(R, 1, 100, false);
    assert(isequal(S1, pairwiseCov(R, 100)), 'q = 1 differs from pairwiseCov');
    S5 = qDayCovariance(R, 5, 100, true);
    err = max(max(abs(S5 - Sigma) ./ sqrt(diag(Sigma) * diag(Sigma)')));
    assert(err < 0.1, 'q-day covariance / q far from the true covariance (error %.3f)', err);

    % nearest PSD: a PSD matrix is unchanged; an indefinite one is projected
    M = [2 -1 0; -1 2 -1; 0 -1 2];
    [Mp, nNeg] = nearestPSD(M);
    assert(nNeg == 0 && isequal(Mp, M), 'nearestPSD changed a PSD matrix');
    B = [1 0.9 0.9; 0.9 1 -0.9; 0.9 -0.9 1];
    [Bp, nNeg] = nearestPSD(B);
    lam = eig(B);
    assert(nNeg == 1 && min(eig(Bp)) > -1e-12, 'nearestPSD: result not PSD');
    assert(abs(norm(Bp - B, 'fro') - abs(min(lam))) < 1e-12, 'nearestPSD: not the nearest matrix');
end
