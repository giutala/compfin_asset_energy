function testDualBoundDP()
%TESTDUALBOUNDDP Dual bound with the DP martingale: valid and tight.
%   With the martingale and the policy of the (near-exact) DP value
%   function the dual bound must lie above DP and close to it (Meinshausen-
%   Hambly, eq. 8: the bound is tight for the optimal pair), both in the
%   exact case (r = 0) and in the project-like case of swingTestSetup.
    addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..', 'tests'));
    s = swingTestSetup();
    D  = 30;
    Vd = 0.02 * (1:D)';
    cases = {struct('F', 50, 'K', 50, 'Vd', Vd, 'DF', ones(D, 1)), ...
             struct('F', s.F, 'K', s.K, 'Vd', s.Vd, 'DF', s.DF)};
    for c = 1:numel(cases)
        k = cases{c};
        r = dualTestPrices(k.F, k.K, k.Vd, k.DF, 2e4, 2e4, 1000);
        for N = 1:D
            assert(r.dp(N) <= r.upperDP(N) + 3 * r.seUpperDP(N) + 0.02, ...
                'case %d, N = %d: DP %.4f above DP-martingale bound %.4f', c, N, r.dp(N), r.upperDP(N));
            assert(r.upperDP(N) - r.dp(N) < 0.005 * r.dp(N) + 0.02, ...
                'case %d, N = %d: DP-martingale bound %.4f too far above DP %.4f', c, N, r.upperDP(N), r.dp(N));
        end
    end
end
