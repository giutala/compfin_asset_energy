function [sIdx, eIdx, curIdx] = deliveryPeriods(dates, type, h)
%DELIVERYPERIODS Delivery period of each rolling contract on each trading day.
%
%   [sIdx, eIdx, curIdx] = deliveryPeriods(dates, type, h)
%
%   Inputs
%       dates  [nObs x 1] datetime trading dates
%       type   [1 x nC]   char, 'M' / 'Q' / 'Y'
%       h      [1 x nC]   continuation index (1 = front contract)
%   Outputs (months as absolute indices k = 12*year + month - 1, see daysInMonthIdx)
%       sIdx   [nObs x nC] first delivery month   (tau_s in G&S)
%       eIdx   [nObs x nC] last delivery month    (tau_e in G&S)
%       curIdx [nObs x 1]  month of the trading date itself
%
%   Conventions of the dataset (verified on the data: on 04-Nov-2025 the
%   quoted DE Q1 = 101.95 is close to the day-weighted average of DE M2, M3,
%   M4 = 100.65, and DE Y1 = 90.75 is close to the average of Q1..Q4 = 90.23):
%       Mc h : the h-th month after the current one   (Mc1 on 04-Nov-2025 = Dec-2025)
%       Qc h : the h-th quarter after the current one (Qc1 on 04-Nov-2025 = Q1-2026)
%       Yc h : the h-th year after the current one    (Yc1 on 04-Nov-2025 = Cal-2026)
%   These are the same rolling conventions used in Step 1 for the roll days.

    y = year(dates);
    m = month(dates);
    q = quarter(dates);
    curIdx = 12 * y + m - 1;

    nObs = numel(dates);
    nC   = numel(type);
    sIdx = zeros(nObs, nC);
    eIdx = zeros(nObs, nC);
    for j = 1:nC
        switch type(j)
            case 'M'
                s = curIdx + h(j);                    % h months ahead
                e = s;                                % one month
            case 'Q'
                % first month of the next quarter is month 3q+1 of year y,
                % i.e. absolute index 12y + 3q; then move h-1 quarters ahead
                s = 12 * y + 3 * q + 3 * (h(j) - 1);
                e = s + 2;                            % three months
            case 'Y'
                s = 12 * (y + h(j));                  % January of year y+h
                e = s + 11;                           % twelve months
            otherwise
                error('deliveryPeriods:type', 'Unknown contract type %s', type(j));
        end
        sIdx(:, j) = s;
        eIdx(:, j) = e;
    end
end
