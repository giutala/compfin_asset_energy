function vr = varianceRatio(x, q)
%VARIANCERATIO Variance ratio VR(q) = Var(q-day return) / (q Var(daily return)).
%
%   vr = varianceRatio(x, q)
%
%   Under independent increments (G&S Brownian dynamics) VR(q) is about 1.
%   VR < 1 points to mean-reverting noise in the quotes (e.g. bad or stale
%   settlements that are corrected the next days), VR > 1 to positive
%   autocorrelation. q-day returns are overlapping and valid only when all
%   their daily returns are (overlappingReturns).
%
%   Inputs : x [n x 1] daily log-returns (NaN allowed), q horizon in days
%   Output : vr scalar (NaN if there are no valid q-day returns)

    x  = x(:);
    xq = overlappingReturns(x, q);
    vr = var(xq(~isnan(xq))) / (q * var(x(~isnan(x))));
end
