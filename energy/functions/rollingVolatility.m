function vol = rollingVolatility(R, window, minFrac, dt)
%ROLLINGVOLATILITY Trailing moving-window annualised volatility.
%
%   vol = rollingVolatility(R, window, minFrac, dt)
%
%   vol(t,j) = std( R(t-window+1 : t, j) ) / sqrt(dt)
%
%   The window is TRAILING (only past data), i.e. vol(t) is what an analyst
%   could have estimated on day t. The value is set to NaN if fewer than
%   minFrac*window returns are available in the window, so that periods with
%   many missing quotes do not produce unreliable spikes.
%   Used to visualise volatility clustering / regime changes, which the
%   constant-volatility Gaussian HJM model does not capture.

    vol    = movstd(R, [window - 1, 0], 0, 1, 'omitnan') / sqrt(dt);
    nValid = movsum(double(~isnan(R)), [window - 1, 0], 1);
    vol(nValid < minFrac * window) = NaN;
end
