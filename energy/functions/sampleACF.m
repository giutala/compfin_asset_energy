function [acf, confBand, nEff] = sampleACF(x, maxLag)
%SAMPLEACF Sample autocorrelation function of a series with missing values.
%
%   [acf, confBand, nEff] = sampleACF(x, maxLag)
%
%   Implements the estimator of Gardini & Santilli (Sec. 2):
%
%       ACF(k) = 1/((n-k) v) * sum_{i=1}^{n-k} (x_i - m)(x_{i+k} - m),  k = 1..maxLag
%
%   where m and v are the sample mean and (population) variance. Since our
%   return series contain NaN (missing quotes, roll days, removed outliers),
%   the sum is taken over the pairs (x_i, x_{i+k}) that are BOTH available and
%   the normalisation uses the number of such pairs instead of (n-k).
%   The lag k is measured in rows, i.e. trading days.
%
%   Under the null hypothesis of i.i.d. returns, each ACF(k) is approximately
%   N(0, 1/n): confBand = 1.96/sqrt(n) is the 95% band (Bartlett).
%
%   Outputs
%       acf      [maxLag x 1] autocorrelations at lags 1..maxLag
%       confBand scalar, 95% confidence half-width under the i.i.d. null
%       nEff     number of valid observations used

    x     = x(:);
    valid = ~isnan(x);
    nEff  = sum(valid);
    m     = mean(x(valid));
    v     = mean((x(valid) - m).^2);      % population variance, as in the paper
    xc    = x - m;                        % centred series (NaN stays NaN)

    acf = NaN(maxLag, 1);
    for k = 1:maxLag
        prodK = xc(1:end-k) .* xc(1+k:end);   % NaN if either element is missing
        ok    = ~isnan(prodK);
        acf(k) = sum(prodK(ok)) / (sum(ok) * v);
    end
    confBand = 1.96 / sqrt(nEff);
end
