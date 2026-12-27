function testRollingCorrelation()
%TESTROLLINGCORRELATION Vectorised rolling correlation against corrcoef window by window.
%   Two correlated series with missing values: every window with enough
%   common observations must give the corrcoef value, the others NaN.
    rng(7);
    n = 600;  W = 120;  minObs = 80;
    z = randn(n, 2);
    a = z(:, 1);
    b = 0.6 * z(:, 1) + 0.8 * z(:, 2);
    a(rand(n, 1) < 0.15) = NaN;
    b(rand(n, 1) < 0.15) = NaN;
    b(300:360) = NaN;                       % a gap that empties some windows
    rc = rollingCorrelation(a, b, W, minObs);
    for t = 1:n
        if t < W
            assert(isnan(rc(t)), 'incomplete window %d not NaN', t);
            continue;
        end
        w  = (t - W + 1):t;
        ok = ~isnan(a(w)) & ~isnan(b(w));
        if sum(ok) < minObs
            assert(isnan(rc(t)), 'window %d with %d pairs not NaN', t, sum(ok));
        else
            cc = corrcoef(a(w(ok)), b(w(ok)));
            assert(abs(rc(t) - cc(1, 2)) < 1e-12, 'window %d: %.15f vs %.15f', t, rc(t), cc(1, 2));
        end
    end
end
