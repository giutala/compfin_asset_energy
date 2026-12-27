function testCoverReturns()
%TESTCOVERRETURNS 'cover' vs 'residual' returns on a synthetic market with a known answer.
%   Products: April 2025 (Mc3) and Q2-2025 (Qc1), quoted in January 2025.
%   May and June are implied by differences: 'cover' gives them the Q2
%   return, 'residual' the return of (91 Q2 - 30 Apr) / 61.
    dates = datetime(2025, 1, 6:10)';
    apr = [50 51 50.5 52 52]';
    q2  = [45 46 44 47 47.5]';
    panel = buildForwardPanel([apr q2], dates, 'MQ', [3 1], 6);
    Rc = fixedDeliveryReturns(panel, 'cover');
    Rr = fixedDeliveryReturns(panel, 'residual');
    t  = (2:5)';
    residual = (91 * q2 - 30 * apr) / 61;
    assert(max(abs(Rc(t, 3) - log(apr(t) ./ apr(t-1)))) < 1e-12, 'cover: April return');
    assert(max(abs(Rc(t, 3) - Rr(t, 3))) < 1e-12, 'quoted month: cover and residual must coincide');
    assert(max(abs(Rc(t, 4) - log(q2(t) ./ q2(t-1)))) < 1e-12 && isequal(Rc(t, 4), Rc(t, 5)), ...
        'cover: May and June must take the Q2 return');
    assert(max(abs(Rr(t, 4) - log(residual(t) ./ residual(t-1)))) < 1e-10, 'residual: May return');

    % April not quoted on day 4: cover uses Q2 on days 4 and 5, residual discards them
    apr(4) = NaN;
    panel = buildForwardPanel([apr q2], dates, 'MQ', [3 1], 6);
    [Rc, fakeC] = fixedDeliveryReturns(panel, 'cover');
    [Rr, fakeR] = fixedDeliveryReturns(panel, 'residual');
    assert(max(abs(Rc(4:5, 3) - log(q2(4:5) ./ q2(3:4)))) < 1e-12, 'cover: missing day not covered by Q2');
    assert(all(isnan(Rr(4:5, 3))) && all(fakeR(4:5, 3)), 'residual: resolution change not removed');
    assert(~any(fakeC(:)), 'cover mode must not flag fake returns');
end
