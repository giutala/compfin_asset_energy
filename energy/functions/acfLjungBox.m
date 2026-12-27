function [acf, band, LBQ, LBp] = acfLjungBox(R, maxLag, lbLags)
%ACFLJUNGBOX Sample ACF and Ljung-Box tests of every column of a return matrix.
%
%   [acf, band, LBQ, LBp] = acfLjungBox(R, maxLag, lbLags)
%
%   For each series (column of R, NaN allowed): autocorrelations at lags
%   1..maxLag (sampleACF), 95% band under the i.i.d. null, and the
%   Ljung-Box statistic and p-value at each horizon in lbLags
%   (ljungBoxTest). Applied to squared returns it gives the McLeod-Li test.
%   Used by Steps 1 and 2 for the same analysis on different series.
%
%   Inputs : R [n x p] returns; maxLag largest lag; lbLags Ljung-Box horizons
%   Outputs: acf [maxLag x p]; band [p x 1]; LBQ, LBp [p x numel(lbLags)]

    p    = size(R, 2);
    acf  = zeros(maxLag, p);
    band = zeros(p, 1);
    LBQ  = zeros(p, numel(lbLags));
    LBp  = zeros(p, numel(lbLags));
    for j = 1:p
        [acf(:, j), band(j), n] = sampleACF(R(:, j), maxLag);
        for l = 1:numel(lbLags)
            [LBQ(j, l), LBp(j, l)] = ljungBoxTest(acf(:, j), n, lbLags(l));
        end
    end
end
