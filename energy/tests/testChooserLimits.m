function testChooserLimits()
%TESTCHOOSERLIMITS Limits, symmetry, monotonicity and bounds of the Margrabe chooser.
    F1 = 86.9;  F2 = 58;  DF = 0.975;  v = 0.35;
    lb = DF * max(F1, F2);
    ub = DF * (F1 + F2);
    assert(margrabeChooser(F1, F2, 0, DF) == lb, 'v = 0 must give DF*max(F1,F2)');
    assert(abs(margrabeChooser(F1, F2, 1e-6, DF) - lb) < 1e-6, 'v -> 0 not continuous');
    assert(abs(margrabeChooser(F1, F2, 20, DF) - ub) / ub < 1e-10, 'v -> infinity must give DF*(F1+F2)');
    assert(abs(margrabeChooser(F1, 1e-8, v, DF) - DF * F1) < 1e-6, 'F2 -> 0 must give DF*F1');
    assert(abs(margrabeChooser(F2, F1, v, DF) - margrabeChooser(F1, F2, v, DF)) < 1e-10, 'not symmetric');

    vGrid  = linspace(0.01, 3, 200);
    prices = arrayfun(@(x) margrabeChooser(F1, F2, x, DF), vGrid);
    % at small v the price equals DF*F1 to machine precision: non-decreasing up to round-off
    assert(all(diff(prices) >= -1e-12) && prices(end) > prices(1), 'price must increase with v');
    assert(all(prices >= lb - 1e-10 & prices <= ub + 1e-10), 'model-free bounds violated');

    % bounds given the marginal volatilities: rho = +1 and rho = -1
    s1 = 0.30;  s2 = 0.45;
    for rho = linspace(-1, 1, 21)
        p = margrabeChooser(F1, F2, sqrt(max(s1^2 + s2^2 - 2 * rho * s1 * s2, 0)), DF);
        assert(p >= margrabeChooser(F1, F2, abs(s1 - s2), DF) - 1e-12 && ...
               p <= margrabeChooser(F1, F2, s1 + s2, DF) + 1e-12, 'correlation bounds violated');
    end
end
