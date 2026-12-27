function [S, nPair] = pairwiseCov(X, minPairs)
%PAIRWISECOV Sample covariance matrix with pairwise deletion of missing values.
%
%   [S, nPair] = pairwiseCov(X, minPairs)
%
%   S(i,j) is the unbiased sample covariance of columns i and j computed on
%   all rows in which BOTH are available (means also computed on those rows).
%
%   Why pairwise and not listwise (only rows with all columns available)?
%   Listwise deletion discards a day as soon as ONE of the 48 forwards is
%   missing. Missing values are not random: they cluster in turbulent and
%   illiquid periods, so the surviving days are calmer and the variances are
%   underestimated (on the full sample the DE F_M1 volatility drops from 56%
%   to 49%). Pairwise deletion uses, for every entry, all the information
%   available. Its known drawback is that S is not guaranteed to be positive
%   semi-definite: this is checked in Step 3 (and in any case the PCA keeps
%   only the largest eigenvalues, so small negative ones would be discarded).
%
%   Inputs : X [n x p] returns (NaN allowed); minPairs minimum number of common
%            observations required for an entry (error otherwise)
%   Outputs: S [p x p] covariance matrix; nPair [p x p] number of common rows

    p     = size(X, 2);
    valid = ~isnan(X);
    S     = NaN(p);
    nPair = zeros(p);
    for i = 1:p
        for j = i:p
            ok = valid(:, i) & valid(:, j);
            n  = sum(ok);
            nPair(i, j) = n;
            nPair(j, i) = n;
            if n >= minPairs
                xi = X(ok, i) - mean(X(ok, i));
                xj = X(ok, j) - mean(X(ok, j));
                S(i, j) = sum(xi .* xj) / (n - 1);
                S(j, i) = S(i, j);
            end
        end
    end
    if any(isnan(S(:)))
        error('pairwiseCov:fewPairs', ...
            'Some pairs have fewer than %d common observations.', minPairs);
    end
end
