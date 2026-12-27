function out = buildMonthlyCurve(p, s, e, curIdx, Hc)
%BUILDMONTHLYCURVE Arbitrage-free step-wise monthly forward curve of one day (G&S Sec. 4.1.1).
%
%   out = buildMonthlyCurve(p, s, e, curIdx, Hc)
%
%   Inputs (only the products QUOTED on that day)
%       p       [1 x n] prices F(t0, tau_s, tau_e) in EUR/MWh
%       s, e    [1 x n] first and last delivery month (absolute month index)
%       curIdx  month of the trading day
%       Hc      number of monthly forwards returned: months curIdx+1 ... curIdx+Hc
%
%   Output struct
%       F          [1 x Hc] monthly forward F_Mh(t0), h = 1..Hc (NaN if not covered)
%       intStart   [1 x Hc] first month of the elementary interval containing month h
%       intEnd     [1 x Hc] last month of that interval
%       isDerived  [1 x Hc] true if the value is NOT a quoted product but is
%                  implied by differences (e.g. a quarter minus two months)
%       isRed      [1 x n]  true for products removed as redundant
%       redGap     [1 x n]  for redundant products: quoted / implied - 1
%       maxRes     max |A a - F| (check of the no-arbitrage constraints)
%       underdet   true if the system had more unknowns than independent equations
%       minValue   smallest value of the curve
%
%   METHOD (G&S Sec. 4.1.1)
%   -----------------------
%   The curve is piecewise constant: eps(u) = sum_i a_i 1_[tau_{i-1}, tau_i](u).
%   Each quoted product must be the time average of the curve on its delivery
%   period (no-arbitrage constraint, G&S eq. in Sec. 4.1.1):
%
%       F(t0, tau_s, tau_e) = 1/(tau_e - tau_s) * int_{tau_s}^{tau_e} eps(u) du
%
%   1) Redundant products. If a product is COMPLETELY covered by products with
%      a finer delivery period (e.g. Q1-2026 when Jan, Feb and Mar 2026 are all
%      quoted) it adds no information and, since quotes are never perfectly
%      consistent, it would make the system inconsistent. As prescribed by G&S
%      it is removed, preserving the finer granularity. The gap between its
%      quote and the value implied by the finer products is stored (redGap):
%      it measures the internal consistency of the market quotes.
%   2) Elementary intervals. The breakpoints tau_0 < ... < tau_M are all the
%      start dates and end dates (+1 month) of the remaining products
%      (G&S Fig. 11). Between two breakpoints the curve is constant. Months
%      not covered by any product are left undefined (NaN).
%   3) Linear system A a = F. A(r,k) = (days of interval k)/(days of product r)
%      if interval k lies in product r, 0 otherwise. Weights are calendar days:
%      base-load contracts deliver the same power in every hour, so the price
%      of a period is the time average of the prices of its sub-periods; using
%      days instead of hours only ignores the +-1 hour of the daylight-saving
%      months (< 0.15%). Discounting within the delivery period is neglected
%      (w(u) = 1 in G&S eq. (3)).
%   4) Solution. After step 1 the system is usually square and has a unique
%      solution. When some products are missing it can be UNDER-determined
%      (more intervals than equations, e.g. a year with only one quarter
%      quoted). Among the infinitely many arbitrage-free curves we choose the
%      one closest to the "naive" curve that assigns to each interval the price
%      of the finest product containing it (prior):
%
%           min_a  sum_k d_k (a_k - prior_k)^2    s.t.  A a = F
%
%      with d_k the days of interval k. With b = D^(1/2)(a - prior) this is a
%      minimum-norm problem, solved with the pseudo-inverse:
%           a = prior + D^(-1/2) pinv(A D^(-1/2)) (F - A prior).
%      When the system is square and non-singular this IS the unique exact
%      solution, so the method coincides with G&S whenever G&S is defined.

    n   = numel(p);
    len = e - s;                           % length in months minus 1 (0 = month)

    % ------------------------------------------------------------------ 1)
    isRed = false(1, n);
    for i = 1:n
        finer = find(s >= s(i) & e <= e(i) & len < len(i));   % finer products inside i
        covered = false(1, len(i) + 1);                       % months of product i
        for f = finer
            covered((s(f):e(f)) - s(i) + 1) = true;
        end
        isRed(i) = ~isempty(finer) && all(covered);
    end
    keep = ~isRed;
    pk = p(keep);  sk = s(keep);  ek = e(keep);
    nK = numel(pk);

    % ------------------------------------------------------------------ 2)
    b    = unique([sk, ek + 1]);           % sorted breakpoints
    intS = b(1:end-1);
    intE = b(2:end) - 1;
    inProd = false(size(intS));            % keep only intervals covered by a product
    for k = 1:numel(intS)
        inProd(k) = any(sk <= intS(k) & ek >= intE(k));
    end
    intS = intS(inProd);
    intE = intE(inProd);
    nI   = numel(intS);

    % ------------------------------------------------------------------ 3)
    dI = zeros(1, nI);                     % calendar days of each interval
    for k = 1:nI
        dI(k) = sum(daysInMonthIdx(intS(k):intE(k)));
    end
    A        = zeros(nK, nI);
    prior    = NaN(1, nI);
    priorLen = Inf(1, nI);
    for r = 1:nK
        inR = intS >= sk(r) & intE <= ek(r);     % intervals that partition product r
        A(r, inR) = dI(inR) / sum(dI(inR));      % day weights, rows sum to 1
        finerHere = inR & (ek(r) - sk(r)) < priorLen;
        prior(finerHere)    = pk(r);             % finest product containing the interval
        priorLen(finerHere) = ek(r) - sk(r);
    end

    % ------------------------------------------------------------------ 4)
    Dm  = 1 ./ sqrt(dI);                   % D^(-1/2), as a row vector
    B   = A .* Dm;                         % A D^(-1/2)  (implicit expansion)
    rhs = pk(:) - A * prior(:);            % F - A prior
    a   = prior(:) + Dm(:) .* (pinv(B) * rhs);
    a   = a';                              % row vector of interval values

    out.maxRes   = max(abs(A * a' - pk(:)));
    out.underdet = rank(A) < nI;
    out.minValue = min(a);

    % ---------------------------------------------- map intervals to months
    out.F         = NaN(1, Hc);
    out.intStart  = NaN(1, Hc);
    out.intEnd    = NaN(1, Hc);
    out.isDerived = false(1, Hc);
    for hh = 1:Hc
        mIdx = curIdx + hh;
        k = find(intS <= mIdx & intE >= mIdx, 1);
        if ~isempty(k)
            out.F(hh)         = a(k);
            out.intStart(hh)  = intS(k);
            out.intEnd(hh)    = intE(k);
            out.isDerived(hh) = ~any(sk == intS(k) & ek == intE(k));
        end
    end

    % ------------------------- consistency of the removed redundant products
    out.isRed  = isRed;
    out.redGap = NaN(1, n);
    for i = find(isRed)
        months = s(i):e(i);
        vals = NaN(size(months));
        for mm = 1:numel(months)
            k = find(intS <= months(mm) & intE >= months(mm), 1);
            if ~isempty(k), vals(mm) = a(k); end
        end
        w = daysInMonthIdx(months);
        implied = sum(w .* vals) / sum(w);       % average implied by the curve
        out.redGap(i) = p(i) / implied - 1;
    end
end
