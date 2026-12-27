function [isGlitch, info] = detectGlitchDays(R, Z, prm)
%DETECTGLITCHDAYS Detect whole dates whose prices are wrong for (almost) all contracts.
%
%   [isGlitch, info] = detectGlitchDays(R, Z, prm)
%
%   A "glitch day" is a trading date in which the vendor published wrong
%   prices for the whole row: most contracts jump on day t and jump back on
%   day t+1 to the previous level. In this dataset, for example, on
%   13-May-2016 all the contracts except the three German yearly ones fall
%   by the same ratio 0.787 (to the third decimal), i.e. a log-return of
%   -0.24 or a price change of -21.3%, and are back to the old level on the
%   next day, while nothing happened in the market.
%
%   Distinguishing a glitch from a genuine market shock (e.g. 24-Feb-2022,
%   the invasion of Ukraine, or 26-Aug-2022, the peak of the crisis) is the
%   key point: in a real shock many contracts move together, but the move is
%   NOT fully reversed the following day. So a day is a glitch only if:
%
%     (a) at least prm.rowFracBig of the quoted contracts have |Z| > prm.k
%         on day t (the move is extreme for most of the curve), and
%     (b) among those contracts that are also quoted on day t+1 (at least
%         prm.minCand of them), at least prm.rowFracRev show a full reversal:
%         |Z(t+1)| > prm.k, opposite sign, and
%         |R(t) + R(t+1)| < prm.revTol * min(|R(t)|, |R(t+1)|),
%         i.e. the price went back (almost) exactly where it was.
%
%   Outputs
%       isGlitch [nObs x 1] true on glitch dates (the PRICE ROW of that date is wrong)
%       info     struct with the intermediate quantities, for reporting

    [nObs, nC] = size(R);

    % Next-day return and z-score aligned with day t (R(t+1,:) placed on row t).
    Rn = [R(2:end, :); NaN(1, nC)];
    Zn = [Z(2:end, :); NaN(1, nC)];

    % (a) Extreme move today, as a fraction of the contracts quoted today.
    %     Comparisons with NaN are false, so NaN never counts as "big".
    big      = abs(Z) > prm.k;
    nQuoted  = sum(~isnan(R), 2);
    fracBig  = sum(big, 2) ./ max(nQuoted, 1);

    % (b) Full reversal tomorrow, among the "big" contracts quoted tomorrow.
    cand     = big & ~isnan(Rn);
    reversal = cand & abs(Zn) > prm.k & sign(R) ~= sign(Rn) & ...
               abs(R + Rn) < prm.revTol * min(abs(R), abs(Rn));
    nCand    = sum(cand, 2);
    fracRev  = sum(reversal, 2) ./ max(nCand, 1);

    % Both conditions must hold.
    isGlitch = fracBig >= prm.rowFracBig & nCand >= prm.minCand & fracRev >= prm.rowFracRev;

    info.fracBig = fracBig;
    info.fracRev = fracRev;
    info.nCand   = nCand;
    info.nObs    = nObs;
end
