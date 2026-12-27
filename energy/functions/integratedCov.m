function Cint = integratedCov(sigmaStar, rows, dtSteps)
%INTEGRATEDCOV Covariance of the log-prices at the horizon for K fixed-delivery products.
%
%   Cint = integratedCov(sigmaStar, rows, dtSteps)
%
%   With step-wise volatility (G&S eq. 8-9) the log-price of product k at
%   the horizon is Gaussian and, by Ito's isometry (G&S eq. 5 and 11),
%
%       Cov[ln F_k(T), ln F_l(T)] = sum_s dtSteps(s) * sum_j sigma*_{r_k(s), j} sigma*_{r_l(s), j}
%
%   where r_k(s) is the row of sigma* used by product k during step s (its
%   time-to-delivery bucket in that period) and dtSteps(s) the length of the
%   step in years.
%
%   Inputs
%       sigmaStar [p x N]      annualised volatility loadings (Step 3)
%       rows      [K x nSteps] row of sigmaStar for product k in step s
%       dtSteps   [nSteps x 1] length of each step in years
%   Output
%       Cint      [K x K]      integrated covariance of the log-prices

    K = size(rows, 1);
    Cint = zeros(K);
    for s = 1:numel(dtSteps)
        A = sigmaStar(rows(:, s), :);          % [K x N] loadings during step s
        Cint = Cint + dtSteps(s) * (A * A');
    end
end
