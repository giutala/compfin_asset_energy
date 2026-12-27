function Xq = overlappingReturns(X, q)
%OVERLAPPINGRETURNS Overlapping q-day log-returns, valid only when all q daily returns are.
%
%   Xq = overlappingReturns(X, q)
%
%   Xq(t,j) = X(t,j) + X(t+1,j) + ... + X(t+q-1,j)
%
%   A q-day return is the sum of q consecutive daily log-returns. If one of
%   them is missing (NaN) the q-day return is not defined and stays NaN:
%   the sum must cover the same q trading days for every product, otherwise
%   the covariance would compare returns over different periods.
%   Used for the covariance of Step 3 and for the variance ratio and the
%   DE-FR synchronicity statistics of Step 1. Vectorised as a sum of q
%   shifted copies of X (q is small), so NaN propagates as required.
%
%   Inputs : X [n x p] daily log-returns (NaN allowed), q horizon in trading days
%   Output : Xq [(n-q+1) x p] overlapping q-day log-returns (row t starts at day t)

    n  = size(X, 1);
    m  = n - q + 1;
    Xq = X(1:m, :);
    for s = 1:q-1
        Xq = Xq + X(1+s:m+s, :);
    end
end
