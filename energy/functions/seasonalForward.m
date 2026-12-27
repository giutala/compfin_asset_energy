function [Fs, ratio] = seasonalForward(F0, deliv0, targetMonth, refYear)
%SEASONALFORWARD Proxy of a seasonal monthly forward for a year quoted only as a Cal product.
%
%   [Fs, ratio] = seasonalForward(F0, deliv0, targetMonth, refYear)
%
%   At t0 the whole of 2027 is priced by the Cal-2027 product, so the flat
%   curve of G&S Sec. 4.1.1 gives every month of 2027 the same forward. The
%   2026 curve shows a strong seasonality (e.g. FR Q2-2026 at 31 against a
%   Cal-2026 around 56). As an ORDER OF MAGNITUDE sensitivity, the month of
%   2027 is given the quarter/Cal ratio of the reference year:
%
%       Fs = F0(targetMonth) * avg_quarter(refYear) / avg_year(refYear)
%
%   with day-weighted averages of the reference-year curve, where quarter is
%   the quarter of targetMonth. 2026 and 2027 have the same number of days in
%   every month, so the Cal-2027 average is preserved. This is a declared
%   proxy, not a model of the seasonality (a smooth seasonal curve, Benth et
%   al. Ch. 7, is the proper extension).
%
%   Inputs
%       F0          [H x 1] monthly forward curve at t0 (one market)
%       deliv0      [H x 1] datetime, first day of each delivery month of F0
%       targetMonth datetime, first day of the month to adjust
%       refYear     year whose quarter/Cal shape is used (must be fully in the curve)
%   Outputs
%       Fs          adjusted forward of targetMonth
%       ratio       quarter/Cal ratio applied

    F0     = F0(:);
    deliv0 = deliv0(:);
    inRef  = year(deliv0) == refYear;
    if sum(inRef) ~= 12
        error('seasonalForward:refYear', 'The curve does not cover the 12 months of %d.', refYear);
    end
    iTarget = find(deliv0 == targetMonth);
    if isempty(iTarget)
        error('seasonalForward:target', 'The target month is not in the curve.');
    end
    w      = eomday(year(deliv0), month(deliv0));      % calendar days of each month
    inQ    = inRef & quarter(deliv0) == quarter(targetMonth);
    avgCal = sum(w(inRef) .* F0(inRef)) / sum(w(inRef));
    avgQ   = sum(w(inQ) .* F0(inQ)) / sum(w(inQ));
    ratio  = avgQ / avgCal;
    Fs     = F0(iTarget) * ratio;
end
