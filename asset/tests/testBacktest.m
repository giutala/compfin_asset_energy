function testBacktest()
%TESTBACKTEST Drifting weights, turnover and costs of runBacktest.
    % two assets, rebalanced to 50/50 on days 1 and 3; asset 1 gains 10% on day 1
    R = [0.10 0; 0 0; 0 0; 0 0];
    Wt = [0.5 0.5; 0.5 0.5];
    [gross, net, to] = runBacktest(Wt, R, [1; 3], 0.001);
    assert(abs(gross(1) - 0.05) < 1e-15, 'portfolio return of day 1');
    wDrift = [0.55; 0.5] / 1.05;                  % weights after day 1
    expTo = sum(abs([0.5; 0.5] - wDrift));
    assert(to(1) == 0 && abs(to(2) - expTo) < 1e-15, 'turnover: entry free, then distance from drifted weights');
    assert(abs(net(3) - (gross(3) - 0.001*expTo)) < 1e-15, 'cost = 10 bps x turnover on the rebalancing day');
    assert(all(net([1 2 4]) == gross([1 2 4])), 'costs only on rebalancing days after the first');
    % no returns, constant targets: no turnover, no cost
    [g0, n0, t0] = runBacktest(Wt, zeros(4,2), [1; 3], 0.001);
    assert(all(g0 == 0) && all(n0 == 0) && all(t0 == 0), 'nothing must happen without returns');
end
