function [R, isRoll, Rall] = computeLogReturns(P, dates, type)
%COMPUTELOGRETURNS Daily log-returns of rolling swap series, roll days removed.
%
%   [R, isRoll, Rall] = computeLogReturns(P, dates, type)
%
%   Inputs
%       P      [nObs x nC] prices (NaN where not quoted; must be > 0 elsewhere)
%       dates  [nObs x 1]  datetime of each row
%       type   [1 x nC]    char, 'M' / 'Q' / 'Y' delivery period of each column
%
%   Outputs
%       R      [nObs x nC] log-returns  x_i = ln(P_{t_i} / P_{t_{i-1}})  (paper,
%              Sec. 2), set to NaN on roll days. First row is NaN.
%       isRoll [nObs x nC] true where a roll occurs between row i-1 and row i
%       Rall   [nObs x nC] log-returns WITHOUT the roll correction (used only
%              to document the size of the roll jumps)
%
%   Why roll days must be removed
%   -----------------------------
%   A column like 'DE M1' is not one contract: it is the front month, whatever
%   it is. On the first trading day of a new month the series switches from
%   (say) the April contract to the May contract. ln(P_t/P_{t-1}) on that day
%   compares the prices of two DIFFERENT products (different delivery
%   periods, different seasonality), so it is not a return and would create
%   artificial jumps ("fake spikes", paper Sec. 5). The same happens to
%   quarterly series at the start of each quarter and to yearly series at the
%   start of each year. Those returns are therefore set to NaN.
%
%   Missing values
%   --------------
%   A return is computed only between two CONSECUTIVE rows that are both
%   quoted. If P_{t-1} or P_t is NaN the return is NaN (NaN propagates in the
%   subtraction). We deliberately do NOT interpolate or forward-fill prices:
%   a forward-filled price produces an artificial zero return followed by a
%   catch-up return: volatility is preserved on average, but the daily
%   distribution (kurtosis, zero returns, autocorrelation) is distorted.

    [nObs, nC] = size(P);

    % Log-prices: P has already been cleaned of non-positive values.
    logP = log(P);

    % Raw log-returns between consecutive rows (NaN propagates automatically).
    Rall = NaN(nObs, nC);
    Rall(2:end, :) = logP(2:end, :) - logP(1:end-1, :);

    % Calendar of the rows: a roll happens when the calendar period of the
    % current row differs from the one of the previous row. The year is also
    % compared so that the rule is correct even across very long gaps.
    y = year(dates);
    m = month(dates);
    q = quarter(dates);
    newMonth   = [false; (m(2:end) ~= m(1:end-1)) | (y(2:end) ~= y(1:end-1))];
    newQuarter = [false; (q(2:end) ~= q(1:end-1)) | (y(2:end) ~= y(1:end-1))];
    newYear    = [false;  y(2:end) ~= y(1:end-1)];

    % Assign the relevant roll calendar to each column according to its type.
    isRoll = false(nObs, nC);
    isRoll(:, type == 'M') = repmat(newMonth,   1, sum(type == 'M'));
    isRoll(:, type == 'Q') = repmat(newQuarter, 1, sum(type == 'Q'));
    isRoll(:, type == 'Y') = repmat(newYear,    1, sum(type == 'Y'));

    % Returns cleaned from the roll effect.
    R = Rall;
    R(isRoll) = NaN;
end
