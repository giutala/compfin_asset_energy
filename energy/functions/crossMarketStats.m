function st = crossMarketStats(a, b, q)
%CROSSMARKETSTATS Correlation of two return series at 1 and q days, and lead-lag correlations.
%
%   st = crossMarketStats(a, b, q)
%
%   If market b settles later than market a, part of the common move of day t
%   shows up in a only on day t+1 (and vice versa): the same-day correlation
%   is biased down, corr(a_t, b_t+1) or corr(b_t, a_t+1) is positive, and the
%   correlation of q-day returns recovers the common move (Step 1, Sec. 8.9).
%
%   Inputs : a, b [n x 1] daily log-returns on the same dates (NaN allowed);
%            q horizon of the overlapping returns
%   Output : struct with corr1 (same day), corrQ (q-day returns),
%            leadAB = corr(a_t, b_t+1), leadBA = corr(b_t, a_t+1)

    a = a(:);
    b = b(:);
    st.corr1  = pairCorr(a, b);
    st.corrQ  = pairCorr(overlappingReturns(a, q), overlappingReturns(b, q));
    st.leadAB = pairCorr(a(1:end-1), b(2:end));
    st.leadBA = pairCorr(b(1:end-1), a(2:end));
end

function c = pairCorr(x, y)
%PAIRCORR Correlation on the rows where both series are available.
    ok = ~isnan(x) & ~isnan(y);
    if sum(ok) < 3
        c = NaN;
        return;
    end
    cc = corrcoef(x(ok), y(ok));
    c = cc(1, 2);
end
