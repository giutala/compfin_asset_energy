function testMomentumAndDates()
%TESTMOMENTUMANDDATES Momentum score and the monthly rebalancing calendar (no look-ahead).
    % score: relative, risk-adjusted, winsorised
    pStart = [100 100 100 100];
    pSkip  = [150 110 100 60];
    vol = [0.10; 0.10; 0.10; 0.10];
    [S, raw, mom] = momentumSignal(pSkip, pStart, vol, 2);
    assert(max(abs(mom - [0.5 0.1 0 -0.4])) < 1e-15, 'raw momentum');
    assert(abs(mean(raw)) < 1e-14, 'the score must be relative (zero mean before winsorising)');
    assert(all(abs(S) <= 2) && S(1) == 2 && S(4) == -2, 'winsorisation at +-2');
    % calendar: business days of 2010-2011
    dates = (datetime(2010,1,4):datetime(2011,12,30))';
    dates = dates(~isweekend(dates));
    [formation, effIdx, nInit] = monthlyRebalanceDates(dates, dates(2:end), 12);
    eff = dates(1 + effIdx);
    assert(all(formation < eff), 'Formation_Date must precede Effective_From');
    iForm = arrayfun(@(d) find(dates == d, 1), formation(2:end));
    assert(all(month(dates(iForm + 1)) ~= month(dates(iForm))), 'formation dates must be the last trading day of a month');
    assert(formation(nInit+1) == datetime(2010,12,31), 'first optimised portfolio after 12 months');
    assert(numel(formation) == 24 && nInit == 12, 'one rebalance per month');
end
