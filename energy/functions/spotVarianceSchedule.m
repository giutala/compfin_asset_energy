function [Vd, inc, hDays] = spotVarianceSchedule(sigmaRows, t0, exDays, delivIdx, dt, h0proxy)
%SPOTVARIANCESCHEDULE Variance of ln S(t) for the daily spot of a delivery month (G&S eq. 12).
%
%   [Vd, inc, hDays] = spotVarianceSchedule(sigmaRows, t0, exDays, delivIdx, dt, h0proxy)
%
%   G&S Sec. 3.4 define the spot as the limit of the forward when the
%   delivery period shrinks to the day t itself:
%
%     S(t) = F(t0,t) exp( -1/2 sum_j sum_i (sigma_ij)^2 int_{t0}^{t} 1_{I_i}(t-s) ds
%                         + sum_j sum_i sigma_ij int_{t0}^{t} 1_{I_i}(t-s) dW_j(s) )
%
%   i.e. the spot of day t accumulates the volatility of ALL the fixed-
%   delivery buckets crossed by its delivery month between t0 and t: for a
%   day in November 2027 seen from November 2025, F_M24, then F_M23, ...,
%   F_M1 and finally the current month (h = 0). Hence
%
%       Var[ln S(t)] = sum over trading days s in (t0, t] of dt * ||sigma*_{h(s)}||^2
%
%   The current-month bucket h = 0 (the delivery month itself, "M0") is not
%   quoted, hence not calibrated: its volatility is set equal to the one of
%   bucket h0proxy (= 1, the shortest calibrated product). This is the
%   natural choice in G&S ("if t ~ t0 the volatility of the spot is the one
%   of the fixed delivery products with the shorter time to maturity") and it
%   is a limitation: real day-ahead prices are much more volatile than the
%   front month (G&S Sec. 5 and 6 discuss this).
%
%   Trading days are weekdays (as in bucketSchedule): weekends and the
%   variance they carry are attributed to the next weekday, consistently
%   with the 1/252 clock of the calibration. Exercise days can be any
%   calendar day (power is delivered every day): on a Saturday the spot has
%   the same distribution as on the previous Friday (no new information).
%
%   Inputs
%       sigmaRows [H x N] loadings of the H buckets of ONE market (e.g. DE rows of sigma*)
%       t0        valuation date
%       exDays    [D x 1] exercise (delivery) days, chronological
%       delivIdx  delivery month (absolute month index, see daysInMonthIdx)
%       dt        trading-day year fraction (1/252)
%       h0proxy   bucket whose volatility is used for h = 0
%   Outputs
%       Vd    [D x 1] Var[ln S(exDays(d))]
%       inc   [D x 1] variance added between exDays(d-1) and exDays(d) (inc(1) = Vd(1))
%       hDays struct with the buckets crossed up to the last day (for reporting)

    H = size(sigmaRows, 1);
    var2 = sum(sigmaRows.^2, 2);              % annual variance of each bucket
    D  = numel(exDays);
    Vd = zeros(D, 1);
    for d = 1:D
        [hList, nDays] = bucketSchedule(t0, exDays(d), delivIdx);
        hUse = hList;
        hUse(hUse == 0) = h0proxy;            % current month -> proxy bucket
        if any(hUse < 1 | hUse > H)
            error('spotVarianceSchedule:bucket', 'Buckets outside 1..%d.', H);
        end
        Vd(d) = sum(nDays .* var2(hUse)) * dt;
    end
    inc = [Vd(1); diff(Vd)];
    hDays.hList = hList;
    hDays.nDays = nDays;
end
