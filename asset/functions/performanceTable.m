function Perf = performanceTable(ret, W, labels, periodsPerYear, rfAnnual)
%PERFORMANCETABLE Realised performance of fixed-weight portfolios.
%
%   Perf = performanceTable(ret, W, labels, periodsPerYear, rfAnnual)
%
%   The daily portfolio return is ret * w with the weights held fixed (the
%   convention of Exercises 1-3: no rebalancing, no costs). Each row is the
%   output of the course function computePerformanceMetrics: CAGR
%   (AnnReturn), annualised volatility, maximum drawdown, CAGR-based Sharpe
%   ratio and Calmar ratio.
%
%   Inputs : ret [T x N] daily simple returns; W [N x P] weights;
%            labels {1 x P}; periodsPerYear (252); rfAnnual (0)
%   Output : Perf table with one row per portfolio (RowNames = labels)

    Perf = table();
    for k = 1:size(W, 2)
        Perf = [Perf; computePerformanceMetrics(ret * W(:, k), periodsPerYear, rfAnnual)]; %#ok<AGROW>
    end
    Perf.Properties.RowNames = labels;
end
