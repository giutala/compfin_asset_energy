function testCrossMarketStats()
%TESTCROSSMARKETSTATS Lead-lag correlation and variance ratio on series with a known answer.
    rng(4);
    a = randn(5000, 1);
    b = [NaN; a(1:end-1)];             % b repeats a one day later
    st = crossMarketStats(a, b, 5);
    assert(abs(st.leadAB - 1) < 1e-12, 'corr(a_t, b_t+1) should be 1, got %.4f', st.leadAB);
    assert(abs(st.corr1) < 0.05, 'same-day correlation should be about 0, got %.4f', st.corr1);
    assert(abs(st.corrQ - 0.8) < 0.05, '5-day correlation should be about 4/5, got %.4f', st.corrQ);

    vr = varianceRatio(a, 5);
    assert(abs(vr - 1) < 0.15, 'variance ratio of i.i.d. returns should be about 1, got %.3f', vr);
    x  = randn(5001, 1);
    vrNoise = varianceRatio(diff(x), 5);   % pure noise in the levels: strongly mean-reverting
    assert(vrNoise < 0.5, 'variance ratio of differenced noise should be well below 1, got %.3f', vrNoise);
end
