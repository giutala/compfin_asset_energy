function testSwingStripAndAmerican()
%TESTSWINGSTRIPANDAMERICAN N = D gives the strip of Europeans; N = 1 is worth at least the best European.
    s = swingTestSetup();
    call = swingDP(s.F, s.K, s.Vd, s.inc, s.DF, s.D, 'call', s.G, s.nGH);
    put  = swingDP(s.F, s.K, s.Vd, s.inc, s.DF, s.D, 'put',  s.G, s.nGH);
    both = swingDP(s.F, s.K, s.Vd, s.inc, s.DF, s.D, 'abs',  s.G, s.nGH);
    stripC = sum(s.callE);
    stripP = sum(s.putE);
    % absolute tolerances in EUR, tied to the measured grid error of the DP
    % (~0.005 at N = D with 6001 points)
    assert(abs(call(end) - stripC) < 0.02, 'call N = D: DP %.4f vs strip %.4f', call(end), stripC);
    assert(abs(put(end) - stripP) < 0.01, 'put N = D: DP %.4f vs strip %.4f', put(end), stripP);
    assert(abs(both(end) - stripC - stripP) < 0.02, 'abs N = D: DP vs call + put strip');
    assert(call(2) >= max(s.callE) - 0.002 && put(2) >= max(s.putE) - 0.002, ...
        'N = 1 (American) below the best European');
    assert(call(1) == 0 && put(1) == 0, 'no rights must be worth zero');
end
