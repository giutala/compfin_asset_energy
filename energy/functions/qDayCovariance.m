function [S, nPair, nNegative, minEigRaw] = qDayCovariance(X, q, minPairs, projectPSD)
%QDAYCOVARIANCE Daily covariance estimated from overlapping q-day returns (choice C1).
%
%   [S, nPair, nNegative, minEigRaw] = qDayCovariance(X, q, minPairs, projectPSD)
%
%   Why q-day returns. The model needs Cov(daily log-returns) = dt sigma sigma'
%   (G&S Sec. 3.5). With daily data this holds only if all the products are
%   quoted at the same time and without microstructure noise. German and
%   French settlements are not synchronous (Step 1, Sec. 8.9: positive lead-lag
%   correlation and a DE-FR correlation that grows with the horizon), so the
%   daily covariance underestimates the cross-market covariance. Over q days
%   most of the lagged co-movement falls inside the window: with a one-day
%   lag, E[S]_ab is about c0 + (q-1)/q (c(+1) + c(-1)), so q = 5 recovers 80%
%   of the lagged part (c0 = same-day covariance, c(+-1) = lag-one cross
%   covariances). Under the model (independent increments) the q-day
%   covariance is q times the daily one:
%
%       S = pairwiseCov(q-day returns) / q
%
%   q = 1 gives back the daily pairwise covariance (literal G&S).
%
%   Inputs
%       X          [n x p] daily log-returns (NaN allowed)
%       q          horizon in trading days
%       minPairs   minimum common q-day returns per entry (see pairwiseCov)
%       projectPSD true -> nearest PSD matrix if negative eigenvalues appear
%   Outputs
%       S          [p x p] daily covariance
%       nPair      [p x p] common q-day returns per entry
%       nNegative  negative eigenvalues set to zero by the projection
%       minEigRaw  smallest eigenvalue before the projection

    Xq = overlappingReturns(X, q);
    [Sq, nPair] = pairwiseCov(Xq, minPairs);
    S = Sq / q;
    minEigRaw = min(eig((S + S') / 2));
    nNegative = 0;
    if projectPSD
        [S, nNegative] = nearestPSD(S);
    end
end
