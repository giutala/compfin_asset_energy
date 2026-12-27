function testDualBoundProjectLike()
%TESTDUALBOUNDPROJECTLIKE Synthetic swing close to the project (inputs of swingTestSetup).
%   The DP benchmark must lie below the dual upper bound, and the gap
%   between the bounds must be of the order reported by Meinshausen-Hambly
%   (below 2% in their swing, p. 13); the threshold is 4%.
    addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'tests'));
    s = swingTestSetup();
    r = dualTestPrices(s.F, s.K, s.Vd, s.DF, 2e4, 2e4, 1000);
    for N = 1:s.D
        assert(r.dp(N) <= r.upper(N) + 3 * r.seUpper(N), 'N = %d: DP %.4f above upper %.4f', N, r.dp(N), r.upper(N));
        assert(r.lower(N) - 3 * r.seLower(N) <= r.dp(N), 'N = %d: lower %.4f above DP %.4f', N, r.lower(N), r.dp(N));
        assert(r.upper(N) - r.lower(N) < 0.04 * r.dp(N), 'N = %d: gap %.2f%% above 4%%', N, 100 * (r.upper(N) - r.lower(N)) / r.dp(N));
    end
end
