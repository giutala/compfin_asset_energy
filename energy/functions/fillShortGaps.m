function [Pf, isFilled] = fillShortGaps(P, isRoll, maxGap)
%FILLSHORTGAPS Carry the last quote forward over short gaps, never across a roll.
%
%   [Pf, isFilled] = fillShortGaps(P, isRoll, maxGap)
%
%   Used ONLY to build the monthly forward curve (Step 2), not for the
%   statistics of the quoted contracts (Step 1).
%
%   Why it is needed in Step 2
%   --------------------------
%   The curve of day t is obtained from the products quoted on day t. If a
%   product is quoted one day and missing the next, the partition of the
%   delivery horizon changes (e.g. a month that was priced by its own
%   monthly contract becomes the flat remainder of a quarter): the curve
%   "changes resolution" and the day-on-day change of those months is not a
%   market move. Such returns must be discarded, and with intermittent
%   quotes this destroys a large part of the sample. A missing settlement on
%   an illiquid day is best represented by the last available one: it is
%   what a risk system uses as "current price" until a new quote arrives.
%
%   Effect on the statistics: over a gap of k days the filled series shows
%   k-1 zero returns followed by one return equal to the TRUE k-day return,
%   so the sum of squared returns (hence the volatility estimate) is
%   preserved on average, while the day-by-day distribution is distorted
%   (excess zeros, catch-up moves). Limiting the gap keeps this distortion
%   small. This is why Step 1, which studies the distribution of the quotes,
%   uses no filling.
%
%   Rules
%     * at most maxGap consecutive missing days are filled;
%     * never across a roll (isRoll(t,j) true): after a roll the column refers
%       to a different contract, and the old price is not a price for it.
%
%   Inputs : P [nObs x nC] clean prices, isRoll [nObs x nC] roll flags
%            (from computeLogReturns), maxGap max number of days filled
%   Outputs: Pf filled prices, isFilled true where a value was carried forward

    [nObs, nC] = size(P);
    Pf = P;
    isFilled = false(nObs, nC);
    for j = 1:nC
        last = NaN;          % last valid quote of the CURRENT contract
        age  = Inf;          % days since that quote
        for t = 1:nObs
            if isRoll(t, j)
                last = NaN;  % new contract: forget the previous one
                age  = Inf;
            end
            if ~isnan(P(t, j))
                last = P(t, j);
                age  = 0;
            else
                age = age + 1;
                if age <= maxGap && ~isnan(last)
                    Pf(t, j) = last;
                    isFilled(t, j) = true;
                end
            end
        end
    end
end
