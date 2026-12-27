function [wMean, Wb] = resampledMaxSharpe(port, retEst, nResamples, periodsPerYear)
%RESAMPLEDMAXSHARPE Bootstrap-resampled Maximum Sharpe allocation.
%
%   [wMean, Wb] = resampledMaxSharpe(port, retEst, nResamples, periodsPerYear)
%
%   Each sample draws T days with replacement from the estimation returns
%   (whole rows, so the contemporaneous cross-asset dependence is kept),
%   re-estimates the annualised mean and covariance and solves the Maximum
%   Sharpe problem with the constraints of the Portfolio object port. The
%   resampled allocation is the average of the sample weights; since all
%   constraints are linear, the average satisfies them too.
%   The random stream must be set by the caller (rng) for reproducibility.
%
%   Inputs : port Portfolio object with the constraints; retEst [T x N];
%            nResamples; periodsPerYear
%   Outputs: wMean [N x 1] resampled allocation; Wb [N x nResamples]

    [T, N] = size(retEst);
    Wb = zeros(N, nResamples);
    for b = 1:nResamples
        rows   = randi(T, T, 1);
        Rb     = retEst(rows, :);
        muB    = mean(Rb, 1)' * periodsPerYear;
        SigmaB = cov(Rb) * periodsPerYear;
        SigmaB = (SigmaB + SigmaB') / 2;
        Wb(:, b) = estimateMaxSharpeRatio(setAssetMoments(port, muB, SigmaB));
    end
    wMean = mean(Wb, 2);
end
