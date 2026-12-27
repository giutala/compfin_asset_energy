function [price, grid] = swingDP(F, K, Vd, inc, DF, Nmax, side, G, nGH)
%SWINGDP Benchmark price of a one-sided daily swing by dynamic programming on a grid.
%
%   [price, grid] = swingDP(F, K, Vd, inc, DF, Nmax, side, G, nGH)
%
%   Contract: on each of the D days the holder may exercise ONE right and
%   receive (S_d - K)^+ (side 'call', upswing), (K - S_d)^+ (side 'put',
%   downswing) or |S_d - K| (side 'abs': N rights shared by upswing and
%   downswing, rightsMode 'total' of Step 5; the better leg is taken on the day);
%   at most n rights in total. Value for n = 0..Nmax.
%
%   Why an "exact" benchmark exists here: the spot of every day of the
%   delivery month is S_d = F exp(X_d), and X_d is a Gaussian random walk
%   (one-dimensional Markov state): X_1 ~ N(-Vd(1)/2, Vd(1)) and
%   X_d = X_{d-1} - inc(d)/2 + sqrt(inc(d)) Z_d. The swing therefore solves
%   the Bellman recursion on a 1-D grid of x = ln(S/F):
%
%     V_n(D, x) = DF_D * pay(x)                                   (n >= 1)
%     V_n(d, x) = max( C_n(d, x),  DF_d * pay(x) + C_{n-1}(d, x) )
%     C_n(d, x) = E[ V_n(d+1, X_{d+1}) | X_d = x ]
%
%   computed with Gauss-Hermite quadrature (nGH nodes) and linear
%   interpolation on the grid (G points over +-8 standard deviations). The
%   last expectation, over X_1 (day 1, variance Vd(1), kinked value
%   function), uses normal-density weights on the grid instead. The
%   only errors are the grid/quadrature errors, controllable and much smaller
%   than Monte Carlo errors: this is the reference used to TEST the
%   Longstaff-Schwartz algorithm of the paper.
%   (On weekends inc = 0: no new information, C_n(d, x) = V_n(d+1, x).)
%
%   Inputs : F forward of the delivery month; K strike; Vd, inc [D x 1] from
%            spotVarianceSchedule; DF [D x 1] discount factors of the
%            exercise days; Nmax max number of rights; side 'call' / 'put' / 'abs';
%            G grid points; nGH quadrature nodes
%   Outputs: price [(Nmax+1) x 1], value with n = 0..Nmax rights (price(1) = 0)
%            grid  (optional) struct with x [G x 1] (grid of ln(S/F)) and
%                  C [G x (Nmax+1) x D], C(:, n+1, d) = C_n(d, x), the
%                  continuation value with n rights after day d (zero for
%                  d = D); used by the dual bound of extension_dual_bound

    D  = numel(Vd);
    sd = sqrt(Vd(end));
    x  = linspace(-0.5 * Vd(end) - 8 * sd, -0.5 * Vd(end) + 8 * sd, G)';   % grid of ln(S/F)
    S  = F * exp(x);
    switch side
        case 'call'
            pay = max(S - K, 0);
        case 'put'
            pay = max(K - S, 0);
        case 'abs'
            pay = abs(S - K);
        otherwise
            error('swingDP:side', 'Unknown side "%s" (use ''call'', ''put'' or ''abs'').', side);
    end
    [z, w] = gaussHermiteStd(nGH);           % nodes/weights for E[f(Z)], Z ~ N(0,1)

    keep = nargout > 1;
    if keep
        Call = zeros(G, Nmax + 1, D);
    end
    Vn = zeros(G, Nmax + 1);                 % column n+1 = value with n rights
    Vn(:, 2:end) = repmat(DF(D) * pay, 1, Nmax);
    for d = D-1:-1:1
        if inc(d+1) > 0                      % conditional expectation over one step
            C = zeros(G, Nmax + 1);
            for q = 1:nGH
                xp = x - 0.5 * inc(d+1) + sqrt(inc(d+1)) * z(q);
                C  = C + w(q) * interp1(x, Vn, xp, 'linear', 'extrap');
            end
        else
            C = Vn;                          % weekend: no new information
        end
        if keep
            Call(:, :, d) = C;
        end
        Vnew = zeros(G, Nmax + 1);
        Vnew(:, 2:end) = max(C(:, 2:end), DF(d) * pay + C(:, 1:end-1));
        Vn = Vnew;
    end
    % Expectation over X_1 ~ N(-Vd(1)/2, Vd(1)) (day 1 of the delivery
    % period), with normal-density weights on the grid itself. The value
    % function has a kink at the exercise boundary, and Gauss-Hermite nodes
    % on a kinked function converge slowly: on the fine grid the weighted sum
    % (trapezoid rule, tails negligible within +-8 sd) is far more accurate.
    dens  = exp(-(x + 0.5 * Vd(1)).^2 / (2 * Vd(1)));
    w1    = dens / sum(dens);
    price = (w1' * Vn)';
    if keep
        grid = struct('x', x, 'C', Call);
    end
end
