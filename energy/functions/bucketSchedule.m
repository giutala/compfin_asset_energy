function [hList, nDays, hDay, tradingDays] = bucketSchedule(t0, T, delivIdx)
%BUCKETSCHEDULE Time-to-delivery buckets crossed by a fixed-delivery product between t0 and T.
%
%   [hList, nDays, hDay, tradingDays] = bucketSchedule(t0, T, delivIdx)
%
%   A product delivering in the month with absolute index delivIdx
%   (k = 12*year + month - 1, see daysInMonthIdx) is, on trading day t, the
%   fixed-delivery forward F_Mh with h(t) = delivIdx - month index of t.
%   As time passes h decreases (e.g. the April-2027 forward is F_M17 in
%   November 2025 and F_M2 in February 2027), so its volatility moves along
%   the term structure: this is how the model reproduces the Samuelson
%   effect (G&S Sec. 3.3, eq. 8: sigma depends on T* - t through 1_{I_i}).
%
%   Consistently with the calibration (Step 2-3), each daily increment on
%   trading day t is attributed to the bucket h(t), and one trading day lasts
%   dt = 1/252 years. Trading days are approximated by weekdays (exchange
%   holidays are ignored: a handful of days per year).
%
%   Inputs : t0 valuation date, T horizon (datetime), delivIdx delivery month
%   Outputs: hList  [nSteps x 1] buckets crossed, in chronological order
%            nDays  [nSteps x 1] trading days spent in each bucket
%            hDay   [nT x 1]     bucket of every trading day in (t0, T]
%            tradingDays [nT x 1] the trading days in (t0, T]

    tradingDays = (t0 + 1 : T)';                         % calendar days after t0 up to T
    tradingDays = tradingDays(~isweekend(tradingDays));  % weekdays only
    hDay = delivIdx - (12 * year(tradingDays) + month(tradingDays) - 1);
    [hList, ~, ic] = unique(hDay, 'stable');             % chronological order (h decreasing)
    nDays = accumarray(ic, 1);
end
