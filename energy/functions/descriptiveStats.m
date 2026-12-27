function T = descriptiveStats(R, labels, dt)
%DESCRIPTIVESTATS Descriptive statistics and normality diagnostics of returns.
%
%   T = descriptiveStats(R, labels, dt)
%
%   For each column of R (NaN ignored) returns a table with:
%       N          number of valid daily returns
%       Mean       sample mean of daily log-returns
%       StdDaily   daily standard deviation
%       AnnVol     annualised volatility = StdDaily / sqrt(dt)
%       Skew       skewness  E[(x-m)^3]/s^3          (0 for a normal)
%       ExKurt     excess kurtosis E[(x-m)^4]/s^4 - 3 (0 for a normal; > 0 = fat tails)
%       Min, Max   extreme daily returns
%       PctZero    % of exactly zero returns (indicator of stale prices)
%       PctOut3Sd  % of returns beyond 3 std deviations (normal: 0.27%)
%       JB, pJB    Jarque-Bera statistic and p-value (H0: normality)
%
%   Skewness and kurtosis use population moments, consistently with the
%   Jarque-Bera statistic JB = N/6 * (S^2 + ExK^2/4) ~ chi2(2) under H0,
%   whose survival function is exactly exp(-JB/2) (no toolbox needed).

    nC  = size(R, 2);
    out = NaN(nC, 12);
    for j = 1:nC
        x = R(:, j);
        x = x(~isnan(x));
        n = numel(x);
        if n < 3
            continue;                       % not enough data: leave NaN
        end
        m   = mean(x);
        s   = sqrt(mean((x - m).^2));      % population std (for moments)
        S   = mean((x - m).^3) / s^3;
        K   = mean((x - m).^4) / s^4 - 3;
        JB  = n / 6 * (S^2 + K^2 / 4);
        sd  = std(x);                       % unbiased std (for volatility)
        out(j, :) = [n, m, sd, sd / sqrt(dt), S, K, min(x), max(x), ...
                     100 * mean(x == 0), 100 * mean(abs(x - m) > 3 * sd), ...
                     JB, exp(-JB / 2)];
    end
    T = array2table(out, 'RowNames', labels, 'VariableNames', ...
        {'N', 'Mean', 'StdDaily', 'AnnVol', 'Skew', 'ExKurt', 'Min', 'Max', ...
         'PctZero', 'PctOut3Sd', 'JB', 'pJB'});
end
