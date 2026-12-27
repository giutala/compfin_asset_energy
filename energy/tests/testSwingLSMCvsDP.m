function testSwingLSMCvsDP()
%TESTSWINGLSMCVSDP Longstaff-Schwartz (independent paths) agrees with the DP benchmark for every N.
%   The LSMC value of a fixed rule is a lower bound: DP - LSMC must be above
%   -4 standard errors (minus the DP grid error) and below 4 standard errors
%   plus the flexibility premium (at most what a policy can miss).
    s  = swingTestSetup();
    bf = @(x) [ones(size(x)), x / s.F, (x / s.F).^2, (x / s.F).^3];
    DFrow = s.DF';
    rng(6);
    Str = simulateSpotMonth(s.F, s.Vd, s.inc, 4e4, true);
    rng(7);
    Spr = simulateSpotMonth(s.F, s.Vd, s.inc, 4e4, true);
    total = zeros(s.D, 2);                  % [LSMC price, standard error], call + put
    for side = {'call', 'put'}
        if strcmp(side{1}, 'call')
            payTr = max(Str - s.K, 0);  payPr = max(Spr - s.K, 0);  strip = sum(s.callE);
        else
            payTr = max(s.K - Str, 0);  payPr = max(s.K - Spr, 0);  strip = sum(s.putE);
        end
        B = swingLSMC(Str, payTr, DFrow, s.D, bf);
        for n = 1:s.D
            [~, ~, pcv, secv] = swingPolicyValue(Spr, payPr, DFrow, B, n, bf, strip);
            total(n, :) = [total(n, 1) + pcv, sqrt(total(n, 2)^2 + secv^2)];
        end
    end
    dp = swingDP(s.F, s.K, s.Vd, s.inc, s.DF, s.D, 'call', s.G, s.nGH) + ...
         swingDP(s.F, s.K, s.Vd, s.inc, s.DF, s.D, 'put',  s.G, s.nGH);
    gap = dp(2:end) - total(:, 1);
    staticLB = cumsum(sort(s.callE, 'descend')) + cumsum(sort(s.putE, 'descend'));
    premium  = dp(2:end) - staticLB;            % what the best policy adds to the static one
    % 0.02 EUR: grid error of the DP (at N = D the control variate gives se = 0)
    ok  = gap > -4 * total(:, 2) - 0.02 & gap < 4 * total(:, 2) + max(premium, 0) + 0.02;
    assert(all(ok), 'DP and LSMC disagree for N = %s', mat2str(find(~ok)'));
end
