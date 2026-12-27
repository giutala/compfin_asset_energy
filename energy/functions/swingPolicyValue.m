function [price, se, priceCV, seCV] = swingPolicyValue(S, pay, DF, B, N, basisFun, stripExact)
%SWINGPOLICYVALUE Value of a swing by applying a FIXED exercise rule to independent paths.
%
%   [price, se, priceCV, seCV] = swingPolicyValue(S, pay, DF, B, N, basisFun, stripExact)
%
%   The rule estimated by swingLSMC on the training paths is applied
%   forward, day by day, to NEW paths (out-of-sample). Since it is a feasible
%   (generally sub-optimal) exercise strategy, its expected value is a LOWER
%   bound of the true price, free of the look-ahead bias of in-sample
%   estimates.
%
%   Control variate: the strip of European options sum_d DF_d pay_d has a
%   known exact mean (sum of Black prices, stripExact) and is strongly
%   correlated with the swing cash flows (most of the uncertainty is the
%   common level of the spot in the delivery month, accumulated over two
%   years). Y_cv = Y - beta (C - E[C]) keeps the mean and reduces the
%   variance. For N = number of days the swing IS the strip and the
%   corrected estimate is exact (zero variance).
%
%   Inputs : S, pay [M x D] pricing paths (antithetic: first half Z, second -Z);
%            DF [1 x D]; B from swingLSMC; N rights; basisFun; stripExact
%   Outputs: price, se (antithetic standard error); priceCV, seCV with control variate

    [M, D] = size(S);
    disc = pay .* DF;
    Nmax = size(B, 2) - 1;
    nLeft  = N * ones(M, 1);                   % remaining rights on each path
    val  = zeros(M, 1);                      % discounted cash flows collected
    for d = 1:D
        if d < D
            A   = basisFun(S(:, d));
            nb  = size(A, 2);
            Bd  = reshape(B(d, :, :), Nmax + 1, nb);     % [(Nmax+1) x nb]
            thr = sum(A .* Bd(min(nLeft, Nmax) + 1, :), 2); % E[value of the next right | S_d]
            ex  = nLeft > 0 & disc(:, d) > 0 & disc(:, d) >= thr;
        else
            ex  = nLeft > 0 & disc(:, d) > 0;              % last day: exercise if positive
        end
        val(ex) = val(ex) + disc(ex, d);
        nLeft(ex) = nLeft(ex) - 1;
    end
    half  = M / 2;
    price = mean(val);
    se    = std(0.5 * (val(1:half) + val(half+1:end))) / sqrt(half);

    C  = sum(disc, 2) - stripExact;          % control variate with zero mean
    Cc = C - mean(C);
    beta = (Cc' * (val - mean(val))) / (Cc' * Cc);
    vcv  = val - beta * C;
    priceCV = mean(vcv);
    seCV    = std(0.5 * (vcv(1:half) + vcv(half+1:end))) / sqrt(half);
end
