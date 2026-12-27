function [formationDates, effectiveIdx, nInit] = monthlyRebalanceDates(dates, retDates, lookbackMonths)
%MONTHLYREBALANCEDATES Formation and effective dates of a monthly rebalancing rule.
%
%   [formationDates, effectiveIdx, nInit] = monthlyRebalanceDates(dates, retDates, lookbackMonths)
%
%   Formation date = last trading day of each month (the last day whose
%   information is used); effective date = next trading day (the first day
%   on which the new weights are held). A portfolio is optimised only when
%   lookbackMonths calendar months of returns are available and a next
%   trading day exists. Before that the rule holds Equal Weight, rebalanced
%   monthly; the very first formation date is the first price date (no
%   information used), effective on the first return date.
%
%   Inputs : dates [T+1 x 1] price dates; retDates [T x 1] return dates;
%            lookbackMonths length of the estimation window
%   Outputs: formationDates [nDates x 1]; effectiveIdx [nDates x 1] rows of
%            retDates where the new weights start; nInit number of initial
%            Equal Weight dates

    T = numel(retDates);
    monthId = year(retDates)*12 + month(retDates);
    monthEndIdx = find([diff(monthId) ~= 0; true]);    % last trading day of each month
    monthsElapsed = monthId(monthEndIdx) - monthId(1);
    formIdx = monthEndIdx(monthsElapsed >= lookbackMonths-1 & monthEndIdx < T);
    ewIdx = monthEndIdx(monthEndIdx < formIdx(1));
    formationDates = [dates(1); retDates(ewIdx); retDates(formIdx)];
    effectiveIdx = [1; ewIdx+1; formIdx+1];
    nInit = 1 + numel(ewIdx);
end
