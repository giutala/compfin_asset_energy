function [B, inSample] = swingLSMC(S, pay, DF, Nmax, basisFun)
%SWINGLSMC Longstaff-Schwartz regression for a one-sided swing (Dorr, 2003; G&S Sec. 5.2).
%
%   [B, inSample] = swingLSMC(S, pay, DF, Nmax, basisFun)
%
%   Backward induction on simulated paths (TRAINING set). For every day d
%   and every number n of remaining rights, the decision is
%
%       exercise  <=>  DF_d pay_d  >=  E[ V_n(d+1) - V_{n-1}(d+1) | S_d ]
%
%   i.e. use a right today if the cash flow is larger than the expected value
%   of keeping that right for later (the marginal value of a right). The
%   conditional expectation is approximated by least squares on the basis
%   functions of S_d (Longstaff & Schwartz, 2001), as extended to multiple
%   exercise rights by Dorr (2003). Following Longstaff-Schwartz, the
%   regression is used ONLY for the decision; the values carried backward
%   are the realised discounted cash flows of each path.
%
%   Inputs
%       S        [M x D] simulated spot (training paths)
%       pay      [M x D] payoff of one exercise (Q*(S-K)^+ or Q*(K-S)^+)
%       DF       [1 x D] discount factors of the exercise days
%       Nmax     maximum number of rights
%       basisFun handle: S_d [M x 1] -> regressors [M x nb]
%   Outputs
%       B        [D x (Nmax+1) x nb] regression coefficients (decision rule);
%                B(d, n+1, :) estimates E[V_n - V_{n-1} | S_d]
%       inSample [(Nmax+1) x 1] in-sample estimate of the value with n rights
%                (same paths for regression and valuation: slightly biased)

    [M, D] = size(S);
    disc = pay .* DF;                         % discounted cash flow of one exercise
    nb   = size(basisFun(S(:, 1)), 2);
    B    = zeros(D, Nmax + 1, nb);

    % Last day: exercise whenever the payoff is positive (any n >= 1).
    V = zeros(M, Nmax + 1);                   % realised future cash flows, column n+1 = n rights
    V(:, 2:end) = repmat(disc(:, D), 1, Nmax);

    for d = D-1:-1:1
        A = basisFun(S(:, d));
        Vold = V;                             % values from d+1 on, before today's decision
        for n = 1:Nmax
            dV   = Vold(:, n + 1) - Vold(:, n);        % value of the n-th right if kept
            beta = A \ dV;                             % least-squares regression
            B(d, n + 1, :) = beta;
            ex = disc(:, d) > 0 & disc(:, d) >= A * beta;
            V(ex, n + 1) = disc(ex, d) + Vold(ex, n);  % exercise: cash flow + (n-1) rights left
        end
    end
    inSample = mean(V, 1)';
end
