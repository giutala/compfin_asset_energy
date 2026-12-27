function testUnitaryInvariance()
%TESTUNITARYINVARIANCE sigma* U with U orthogonal gives the same law and prices (G&S Remark 1).
    rng(2);
    sigma   = 0.3 * randn(4, 3);       % rows: product 1 buckets (1, 2), product 2 buckets (3, 4)
    [U, ~]  = qr(randn(3));
    rows    = [1 2; 3 4];
    dtSteps = [0.5; 0.25];

    C1 = integratedCov(sigma, rows, dtSteps);
    C2 = integratedCov(sigma * U, rows, dtSteps);
    assert(norm(C1 - C2, 'fro') / norm(C1, 'fro') < 1e-12, 'integrated covariance changes with U');

    v1 = sqrt(C1(1, 1) + C1(2, 2) - 2 * C1(1, 2));
    v2 = sqrt(C2(1, 1) + C2(2, 2) - 2 * C2(1, 2));
    p1 = margrabeChooser(80, 60, v1, 0.97);
    p2 = margrabeChooser(80, 60, v2, 0.97);
    assert(abs(p1 - p2) < 1e-10, 'chooser price changes with U: %.12f vs %.12f', p1, p2);
end
