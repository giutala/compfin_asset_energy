function panel = buildForwardPanel(P, dates, type, h, H)
%BUILDFORWARDPANEL Daily monthly forward curves of one market (loop over trading days).
%
%   panel = buildForwardPanel(P, dates, type, h, H)
%
%   For every trading day t the products quoted on t (non-NaN entries of
%   P(t,:)) are transformed into a step-wise monthly curve with
%   buildMonthlyCurve. The result is the panel of fixed-delivery products
%   F_Mh(t), h = 1..H+1 (G&S Sec. 4.1): F_Mh(t) is the price on day t of the
%   delivery month that starts h months after the current one. One extra
%   month (H+1) is kept because, at a month change, the month that is h
%   months ahead today was h+1 months ahead yesterday (needed for returns).
%
%   Inputs
%       P      [nObs x nC] prices of the products used for ONE country
%       dates  [nObs x 1]  datetime
%       type,h [1 x nC]    contract descriptors
%       H      number of monthly forwards of interest (24 in this project)
%   Output struct panel
%       F, intStart, intEnd, isDerived   [nObs x H+1]  (see buildMonthlyCurve)
%       isRed, redGap                    [nObs x nC]
%       maxRes, underdet, minValue       [nObs x 1]
%       nonPositive                      [nObs x H+1] values <= 0 set to NaN
%       P      [nObs x nC]  prices of the products used (input P)
%       curIdx [nObs x 1], H, Hc

    Hc = H + 1;
    [sIdx, eIdx, curIdx] = deliveryPeriods(dates, type, h);
    [nObs, nC] = size(P);

    panel.F         = NaN(nObs, Hc);
    panel.intStart  = NaN(nObs, Hc);
    panel.intEnd    = NaN(nObs, Hc);
    panel.isDerived = false(nObs, Hc);
    panel.isRed     = false(nObs, nC);
    panel.redGap    = NaN(nObs, nC);
    panel.maxRes    = NaN(nObs, 1);
    panel.underdet  = false(nObs, 1);
    panel.minValue  = NaN(nObs, 1);

    for t = 1:nObs
        av = ~isnan(P(t, :));                       % products quoted today
        if ~any(av)
            continue;                               % no information: curve undefined
        end
        out = buildMonthlyCurve(P(t, av), sIdx(t, av), eIdx(t, av), curIdx(t), Hc);
        panel.F(t, :)         = out.F;
        panel.intStart(t, :)  = out.intStart;
        panel.intEnd(t, :)    = out.intEnd;
        panel.isDerived(t, :) = out.isDerived;
        panel.isRed(t, av)    = out.isRed;
        panel.redGap(t, av)   = out.redGap;
        panel.maxRes(t)       = out.maxRes;
        panel.underdet(t)     = out.underdet;
        panel.minValue(t)     = out.minValue;
    end

    % A non-positive implied month (possible only with strongly inconsistent
    % quotes) has no log-return: it is set to NaN and recorded.
    panel.nonPositive = panel.F <= 0;
    panel.F(panel.nonPositive) = NaN;

    panel.P      = P;        % prices used (needed by the 'cover' returns)
    panel.curIdx = curIdx;
    panel.H      = H;
    panel.Hc     = Hc;
    panel.sIdx   = sIdx;
    panel.eIdx   = eIdx;
end
