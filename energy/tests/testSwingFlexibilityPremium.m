function testSwingFlexibilityPremium()
%TESTSWINGFLEXIBILITYPREMIUM The premium of the optimal policy over the static one comes from discounting.
%   Under the model the spot is a martingale and the payoffs are convex, so
%   with r = 0 the optimal policy exercises on the last N days and the swing
%   equals the static strip: premium zero for every N (up to the grid error).
%   With r = 2% the premium must be strictly positive for 1 <= N < D (early
%   exercise of deep in-the-money rights pays) and vanish at N = D.
    s = swingTestSetup();
    for r = [0 0.02]
        DF = exp(-r * (2 + (0:s.D-1)' / 365));
        callE = blackPrice(s.F, s.K, s.Vd, DF, true);
        putE  = blackPrice(s.F, s.K, s.Vd, DF, false);
        dp = swingDP(s.F, s.K, s.Vd, s.inc, DF, s.D, 'call', s.G, s.nGH) + ...
             swingDP(s.F, s.K, s.Vd, s.inc, DF, s.D, 'put',  s.G, s.nGH);
        static = cumsum(sort(callE, 'descend')) + cumsum(sort(putE, 'descend'));
        premium = dp(2:end) - static;
        if r == 0
            assert(all(abs(premium) < 0.02), 'r = 0: premium %.4f should be zero', max(abs(premium)));
        else
            assert(all(premium(1:s.D-1) > 0.05), 'r = 2%%: premium %.4f not positive', min(premium(1:s.D-1)));
            assert(abs(premium(s.D)) < 0.02, 'r = 2%%: premium at N = D %.4f should be zero', premium(s.D));
        end
    end
end
