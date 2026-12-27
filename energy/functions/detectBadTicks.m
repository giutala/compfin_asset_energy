function [badTick, reversal, idio] = detectBadTicks(R, Z, country, prm)
%DETECTBADTICKS Detect isolated wrong prices ("bad ticks") of single contracts.
%
%   [badTick, reversal, idio] = detectBadTicks(R, Z, country, prm)
%
%   A bad tick is a single price P(t,j) that is clearly out of line: the
%   contract jumps on day t, comes back on day t+1, and nothing similar
%   happens to the other contracts of the same market on day t. Example in
%   this dataset: DE M1 on 04-Dec-2017 is 38.70 EUR/MWh between 45.60 and
%   45.50, while the rest of the German curve is flat.
%
%   Conditions (all required) for the price of contract j on day t:
%     1) |Z(t,j)| > k and |Z(t+1,j)| > k            (two extreme returns)
%     2) sign(R(t,j)) ~= sign(R(t+1,j))             (up-down or down-up)
%     3) |R(t,j) + R(t+1,j)| < revTol * min(|R(t,j)|, |R(t+1,j)|)
%                                                   (back to the old level)
%     4) median over the OTHER contracts of the same country of |Z(t,.)|
%        is below idioTol                           (the market did not move)
%
%   Condition 4 is what protects genuine market moves: if the whole German
%   curve jumps, the move is information, not an error.
%
%   Why this matters for the statistics: a bad tick generates two large
%   returns of opposite sign. This inflates volatility and kurtosis and
%   creates an artificial NEGATIVE lag-1 autocorrelation, i.e. it would bias
%   exactly the properties we are going to test.
%
%   Note on indices: R(t) = ln P(t) - ln P(t-1) and R(t+1) = ln P(t+1) - ln P(t),
%   so a flag on row t of badTick refers to the PRICE P(t,j).

    [nObs, nC] = size(R);
    Rn = [R(2:end, :); NaN(1, nC)];
    Zn = [Z(2:end, :); NaN(1, nC)];

    % Conditions 1-3: extreme move immediately and fully reversed.
    reversal = abs(Z) > prm.k & abs(Zn) > prm.k & sign(R) ~= sign(Rn) & ...
               abs(R + Rn) < prm.revTol * min(abs(R), abs(Rn));

    % Condition 4: idiosyncratic move (the rest of the same market is calm).
    idio = false(nObs, nC);
    for j = 1:nC
        others  = strcmp(country, country{j});
        others(j) = false;
        mktZ    = median(abs(Z(:, others)), 2, 'omitnan');   % typical |Z| of the market
        idio(:, j) = mktZ < prm.idioTol;                     % NaN -> false
    end

    badTick = reversal & idio;
end
