function [R, isFake, isDerivedRet] = fixedDeliveryReturns(panel, mode)
%FIXEDDELIVERYRETURNS Daily log-returns of the monthly forwards F_Mh, fake spikes removed.
%
%   [R, isFake, isDerivedRet] = fixedDeliveryReturns(panel, mode)
%
%   For bucket h on day t, let m = curIdx(t) + h be the delivery month that
%   is h months ahead today. The return is computed on the SAME delivery
%   month between t-1 and t and attributed to its time to delivery h on day
%   t (as in the model, where the volatility depends on time to maturity).
%   On a normal day month m was also h months ahead yesterday; on the first
%   trading day of a new month it was h+1 months ahead. Comparing the same
%   delivery month means that no "roll day" has to be discarded.
%
%   mode 'residual' (literal reading of G&S): return of the curve value,
%
%       R(t,h) = ln F(t, month m) - ln F(t-1, month m)
%
%     Fake spikes (G&S Sec. 5: "fake spikes in log-returns might be created
%     and they must be removed"). The return is computed only if month m
%     belongs to the SAME elementary interval of the curve on both days. If
%     the interval changed (e.g. on day t-1 month m was the flat remainder of
%     a quarter and on day t it is priced by its own monthly contract, or a
%     product disappeared and two intervals merged), the change of F reflects
%     a change in the resolution of the curve, not a market move: isFake = true.
%     A month implied by differences (e.g. a quarter minus two quoted months,
%     day-weighted) gets the return of that residual, which amplifies the
%     noise of non-synchronous settlements: its volatility is inflated.
%
%   mode 'cover' (choice C3 of the report): the return of the finest product
%     containing month m that is quoted on BOTH days,
%
%       R(t,h) = ln P_j(t) - ln P_j(t-1),   j = finest quoted product containing m
%
%     A month with its own quote on both days keeps its own return (equal to
%     the 'residual' one, since the curve reprices the quotes exactly). A
%     month implied by differences takes the return of the product that
%     contains it, i.e. the variance of a traded contract. On the days when a
%     finer product appears or disappears the containing product is used, so
%     no return is lost and there are no fake spikes (isFake stays false).
%     The flat curve of G&S Sec. 4.1.1 gives such a month the level implied by
%     the containing product: in this mode its return is consistent with it.
%
%   Inputs
%       panel   output of buildForwardPanel
%       mode    'residual' or 'cover' (default 'residual')
%   Outputs
%       R            [nObs x H] log-returns (NaN where not computable)
%       isFake       [nObs x H] true where removed because of a resolution change
%       isDerivedRet [nObs x H] true if month m is implied by differences on day t

    if nargin < 2
        mode = 'residual';
    end
    if ~any(strcmp(mode, {'residual', 'cover'}))
        error('fixedDeliveryReturns:mode', 'Unknown mode "%s" (use ''residual'' or ''cover'').', mode);
    end
    useCover = strcmp(mode, 'cover');

    F   = panel.F;
    iS  = panel.intStart;
    iE  = panel.intEnd;
    cur = panel.curIdx;
    H   = panel.H;
    Hc  = panel.Hc;
    nObs = size(F, 1);

    % Index of the same delivery month yesterday: bucket hh on day t was
    % bucket hh + shift(t) on day t-1 (shift = 1 on the first day of a month).
    % Everything is computed for all days at once (rows 2..nObs).
    shift = cur(2:end) - cur(1:end-1);                 % [nObs-1 x 1]
    hh    = repmat(1:H, nObs - 1, 1);                  % bucket today
    hp    = hh + shift;                                % bucket yesterday
    ok    = hp >= 1 & hp <= Hc;
    tt    = repmat((2:nObs)', 1, H);
    iT    = sub2ind(size(F), tt, hh);                  % (t, hh)
    iY    = sub2ind(size(F), tt(ok) - 1, hp(ok));      % (t-1, hp), valid entries only

    R            = NaN(nObs, H);
    isFake       = false(nObs, H);
    isDerivedRet = false(nObs, H);
    Rv = NaN(nObs - 1, H);
    Fv = false(nObs - 1, H);
    if useCover
        rc = coverReturns(panel, cur, H);              % [nObs x H]
        rc = rc(2:end, :);
        okC = ok & ~isnan(F(iT));
        Rv(okC) = rc(okC);
    else
        Ft = F(iT(ok));
        Fy = F(iY);
        same  = iS(iT(ok)) == iS(iY) & iE(iT(ok)) == iE(iY);
        avail = ~isnan(Ft) & ~isnan(Fy);               % curve available on both days
        r = NaN(size(Ft));
        r(avail & same) = log(Ft(avail & same) ./ Fy(avail & same));
        Rv(ok) = r;
        Fv(ok) = avail & ~same;                        % resolution change: not a return
    end
    R(2:end, :)      = Rv;
    isFake(2:end, :) = Fv;
    der = panel.isDerived(:, 1:H);
    isDerivedRet(2:end, :) = der(2:end, :) & ~isnan(Rv);
end

function R = coverReturns(panel, cur, H)
%COVERRETURNS Log-return between t-1 and t of the finest product containing month cur(t)+h.
%   A product counts only if it is quoted on both days (on day t-1 it may
%   sit in another column, after a roll: the first column with the same
%   delivery period is taken). Among products of the same length the first
%   column is taken. NaN if no product qualifies. Vectorised over the days
%   (third dimension of the arrays = products).
    P = panel.P;
    [nObs, p] = size(P);
    sT = panel.sIdx(2:end, :);   eT = panel.eIdx(2:end, :);
    sY = panel.sIdx(1:end-1, :); eY = panel.eIdx(1:end-1, :);
    Pt = P(2:end, :);            Py = P(1:end-1, :);
    % match(t, j, k): product j today has the delivery period of column k yesterday
    match = permute(sT, [1 2 3]) == permute(sY, [1 3 2]) & ...
            permute(eT, [1 2 3]) == permute(eY, [1 3 2]) & permute(~isnan(Py), [1 3 2]);
    [hasK, kFirst] = max(match, [], 3);                % first matching column
    idxY = sub2ind([nObs - 1, p], repmat((1:nObs - 1)', 1, p), kFirst);
    rj = log(Pt ./ Py(idxY));
    rj(~hasK | isnan(Pt)) = NaN;                       % [nObs-1 x p]
    % finest product containing month m = cur(t) + h
    m   = cur(2:end) + (1:H);                          % [nObs-1 x H]
    m   = permute(m, [1 2 3]);
    s3  = permute(sT, [1 3 2]);  e3 = permute(eT, [1 3 2]);
    len = repmat(e3 - s3, 1, H, 1);
    len(~(m >= s3 & m <= e3 & permute(~isnan(rj), [1 3 2]))) = Inf;
    [minLen, jBest] = min(len, [], 3);                 % ties -> first column
    idx = sub2ind([nObs - 1, p], repmat((1:nObs - 1)', 1, H), jBest);
    Rv  = rj(idx);
    Rv(isinf(minLen)) = NaN;
    R = [NaN(1, H); Rv];
end
