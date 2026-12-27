function [bound, se, boundPaths] = swingDualUpperBound(S, F, pay, DF, Vd, contFun, Nmax, nGH)
%SWINGDUALUPPERBOUND Dual upper bound of a one-sided swing (Meinshausen-Hambly, 2004).
%
%   [bound, se, boundPaths] = swingDualUpperBound(S, F, pay, DF, Vd, contFun, Nmax, nGH)
%
%   Meinshausen and Hambly (2004, Thm 3.1, preprint p. 4) write the marginal
%   value of the n-th right as a dual problem: for ANY exercise policy of the
%   other n-1 rights and ANY martingale M with M_0 = 0,
%
%       E[ max over the days u not used by the policy of (Z_u - M_u) ]  >=  Delta V_n,
%
%   and the sum over n = 1..N gives an upper bound of the price with N
%   rights (eq. 9-10, p. 5). The bound is tight for the optimal policy and
%   the martingale whose increments are the martingale part of the marginal
%   value function (eq. 8). Both are built from an estimate of the marginal
%   continuation values c_n(d, s) = E_d[Delta V_n(d+1)], passed as the
%   handle contFun: the Longstaff-Schwartz regressions of Step 5
%   (lsmcContinuation) or the DP value function (dpContinuation):
%     - policy (Def. 3.4, p. 5-6): exercise with n rights left when
%       Z_d > 0 and Z_d >= c_n(d, S_d);
%     - marginal value function (eq. 19, p. 14), from the marginal
%       continuation values c_n = E_d[Delta V_n(d+1)]:
%           Delta V_1 = max(Z, c_1)
%           Delta V_n = c_{n-1} + max(Z, c_n) - max(Z, c_{n-1}),  n >= 2;
%     - martingale increments (eq. 12, p. 6): Delta V(d, X_d) - E_{d-1}[Delta V(d, X_d)].
%       MH estimate the conditional expectation with k inner Monte Carlo
%       samples (eq. 13). Here the spot is a Gaussian random walk in
%       x = ln(S/F) (Step 5), so the expectation over one step is computed
%       with nGH Gauss-Hermite nodes, without nested simulation. Day 1 is
%       different: the step from t0 has the large variance Vd(1) and the
%       value function a kink, so that expectation (the same for all
%       paths) is computed with normal-density weights on a fine grid,
%       as in swingDP.
%   Time 0 is the valuation date t0 (no information, payoff 0); the
%   exercise days are 1..D. On weekends (Vd does not grow) the increment of
%   the martingale is zero.
%
%   Inputs
%       S        [M x D] spot paths, independent of the training paths
%                (antithetic: rows 1..M/2 paired with M/2+1..M)
%       F        forward of the delivery month (regressors are in S/F)
%       pay      handle s -> payoff of one exercise (Q*(s-K)^+ or Q*(K-s)^+)
%       DF       [1 x D] discount factors of the exercise days
%       Vd       [D x 1] Var[ln S] of the exercise days (spotVarianceSchedule)
%       contFun  handle (s, d, n) -> c_n(d, s) [numel(s) x 1], discounted to
%                t0, for d = 1..D-1; n scalar or one value per row of s
%       Nmax     largest number of rights
%       nGH      Gauss-Hermite nodes for the one-step expectation
%   Outputs
%       bound      [Nmax x 1] upper bound for N = 1..Nmax
%       se         [Nmax x 1] standard error (antithetic pairs)
%       boundPaths [M x Nmax] upper bound on each path

    [M, D] = size(S);
    DF  = DF(:)';
    Vd  = Vd(:);
    inc = [Vd(1); diff(Vd)];
    X   = log(S / F);
    Z   = pay(S) .* DF;                                 % discounted payoff of one exercise
    [z, w] = gaussHermiteStd(nGH);
    sd1   = sqrt(Vd(1));                             % day-1 law: x ~ N(-Vd(1)/2, Vd(1))
    x1    = linspace(-0.5 * Vd(1) - 8 * sd1, -0.5 * Vd(1) + 8 * sd1, 4001)';
    dens1 = exp(-(x1 + 0.5 * Vd(1)).^2 / (2 * Vd(1)));
    w1    = dens1 / sum(dens1);

    % Martingale increments for every index n = 1..Nmax and every day: they
    % do not depend on which right is being valued, so they are computed once.
    incM = zeros(Nmax, M, D);
    for d = 1:D
        if d > 1
            xPrev = X(:, d - 1);
        end
        for n = 1:Nmax
            now = marginalValue(X(:, d), d, n);
            if d == 1                                    % t0: x = 0 on every path
                expected = w1' * marginalValue(x1, 1, n);
            elseif inc(d) == 0
                expected = marginalValue(xPrev, d, n);
            else
                xNext = xPrev - 0.5 * inc(d) + sqrt(inc(d)) * z';   % [M x nGH]
                values = marginalValue(xNext(:), d, n);
                expected = reshape(values, M, nGH) * w;
            end
            incM(n, :, d) = now - expected;
        end
    end

    % Dual bound of the m-th right, policy of the other m-1 rights.
    boundPaths = zeros(M, Nmax);
    rows = (1:M)';
    total = zeros(M, 1);
    for m = 1:Nmax
        nLeft = (m - 1) * ones(M, 1);
        mart  = zeros(M, 1);
        best  = zeros(M, 1);                             % u = t0: payoff 0, M_0 = 0
        for d = 1:D
            index = 1 + nLeft;                           % rights held by the policy at the start of d, plus the one valued
            mart  = mart + incM(sub2ind(size(incM), index, rows, d * ones(M, 1)));
            if d < D
                thr = contFun(S(:, d), d, max(nLeft, 1));
            else
                thr = zeros(M, 1);
            end
            ex = nLeft > 0 & Z(:, d) > 0 & Z(:, d) >= thr;
            best(~ex) = max(best(~ex), Z(~ex, d) - mart(~ex));
            nLeft = nLeft - ex;
        end
        total = total + best;
        boundPaths(:, m) = total;
    end
    half  = M / 2;
    bound = mean(boundPaths, 1)';
    se    = std(0.5 * (boundPaths(1:half, :) + boundPaths(half+1:end, :)), 0, 1)' / sqrt(half);

    function v = marginalValue(x, d, n)
        % Delta V_n(d, x) from the marginal continuation values (MH eq. 19); zero continuation on the last day.
        s  = F * exp(x);
        Zx = pay(s) * DF(d);
        if d < D
            cN = contFun(s, d, n);
        else
            cN = zeros(size(s));
        end
        if n == 1
            v = max(Zx, cN);
            return;
        end
        if d < D
            cPrev = contFun(s, d, n - 1);
        else
            cPrev = zeros(size(s));
        end
        v = cPrev + max(Zx, cN) - max(Zx, cPrev);
    end
end
