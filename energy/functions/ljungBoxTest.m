function [Q, pValue] = ljungBoxTest(acf, n, h)
%LJUNGBOXTEST Ljung-Box portmanteau test of no autocorrelation up to lag h.
%
%   [Q, pValue] = ljungBoxTest(acf, n, h)
%
%       Q = n (n+2) * sum_{k=1}^{h} acf(k)^2 / (n-k)   ~  chi2(h) under H0
%
%   H0: the first h autocorrelations are jointly zero (no linear dependence).
%   The ACF plot checks each lag separately; the Ljung-Box test checks them
%   jointly and therefore controls the "multiple testing" problem of looking
%   at 20 bands at the same time.
%   Applied to SQUARED returns it is the McLeod-Li test for ARCH effects
%   (volatility clustering).
%
%   The chi-square survival function is written with the regularised upper
%   incomplete gamma function, so no toolbox is needed:
%       P(chi2(h) > Q) = gammainc(Q/2, h/2, 'upper').
%
%   Inputs : acf vector of autocorrelations (at least h lags), n number of
%            observations, h number of lags tested
%   Outputs: Q statistic, pValue

    k      = (1:h)';
    Q      = n * (n + 2) * sum(acf(1:h).^2 ./ (n - k));
    pValue = gammainc(Q / 2, h / 2, 'upper');
end
