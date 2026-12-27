function testPerformanceMetrics()
%TESTPERFORMANCEMETRICS Course metrics on series with a known answer.
    % constant daily return: CAGR = (1+r)^252 - 1, no drawdown
    r = 0.0004;
    m = computePerformanceMetrics(r * ones(504, 1), 252, 0);
    assert(abs(m.AnnReturn - ((1 + r)^252 - 1)) < 1e-12, 'CAGR of a constant return');
    assert(m.MaxDrawdown == 0 && isnan(m.Calmar), 'a rising series has no drawdown');
    % +10% then -50% then +20%: wealth 1.1, 0.55, 0.66 -> drawdown 0.66/1.1 - 1 at its worst = -50%
    m = computePerformanceMetrics([0.10; -0.50; 0.20], 252, 0);
    assert(abs(m.MaxDrawdown - (0.55/1.1 - 1)) < 1e-12, 'maximum drawdown');
    assert(abs(m.Sharpe - m.AnnReturn / m.AnnVol) < 1e-12, 'Sharpe = CAGR / volatility');
    assert(abs(m.AnnVol - std([0.10; -0.50; 0.20]) * sqrt(252)) < 1e-12, 'annualised volatility');
    % performanceTable holds the weights fixed: same as the course function on ret*w
    rng(1);
    R = 0.01 * randn(300, 3);
    w = [0.2; 0.3; 0.5];
    P = performanceTable(R, [w, [1; 0; 0]], {'mix', 'first'}, 252, 0);
    ref = computePerformanceMetrics(R * w, 252, 0);
    assert(abs(P{'mix', 'AnnReturn'} - ref.AnnReturn) < 1e-15, 'performanceTable differs from the course function');
end
