function testSwingBoundsMonotonicity()
%TESTSWINGBOUNDSMONOTONICITY Static LB <= DP <= strip, value increasing in N, call side decreasing in K.
    s = swingTestSetup();
    call = swingDP(s.F, s.K, s.Vd, s.inc, s.DF, s.D, 'call', s.G, s.nGH);
    put  = swingDP(s.F, s.K, s.Vd, s.inc, s.DF, s.D, 'put',  s.G, s.nGH);
    total = call(2:end) + put(2:end);
    staticLB = cumsum(sort(s.callE, 'descend')) + cumsum(sort(s.putE, 'descend'));
    strip = sum(s.callE) + sum(s.putE);
    assert(all(diff([0; total]) > 0), 'swing value must increase with N');
    % absolute tolerance 0.02 EUR: the measured grid error at N = D is ~0.005,
    % well below the flexibility premium (~0.5 EUR) that the bounds bracket
    assert(all(staticLB <= total + 0.02), 'static lower bound violated');
    assert(all(total <= strip + 0.02), 'strip upper bound violated');

    N = 15;
    callK = zeros(1, 3);  putK = zeros(1, 3);
    Ks = [35 40 45];
    for k = 1:3
        c = swingDP(s.F, Ks(k), s.Vd, s.inc, s.DF, N, 'call', s.G, s.nGH);
        p = swingDP(s.F, Ks(k), s.Vd, s.inc, s.DF, N, 'put',  s.G, s.nGH);
        callK(k) = c(N + 1);
        putK(k)  = p(N + 1);
    end
    assert(all(diff(callK) < 0) && all(diff(putK) > 0), 'monotonicity in K violated');
end
