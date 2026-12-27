function isOut = filterOutliersCartea(R, k)
%FILTEROUTLIERSCARTEA Iterative global k-sigma outlier filter (Cartea & Figueroa, 2005).
%
%   isOut = filterOutliersCartea(R, k)
%
%   This is the filter quoted in Gardini & Santilli (Sec. 5): for each
%   series, returns farther than k standard deviations from the mean are
%   removed, mean and standard deviation are recomputed on the remaining
%   data, and the procedure is repeated until no more returns are removed.
%
%   It is implemented here ONLY for comparison. With 10 years of data and
%   strongly time-varying volatility, a GLOBAL standard deviation is
%   dominated by the calm years, so this filter removes a large share of the
%   2021-2023 crisis returns: it deletes a market regime, not data errors.
%   The main script shows this and uses the local robust filter instead.
%
%   Inputs : R [nObs x nC] returns (NaN allowed), k number of std deviations
%   Output : isOut [nObs x nC] logical, true for removed returns

    [~, nC] = size(R);
    isOut = false(size(R));
    for j = 1:nC
        x = R(:, j);
        while true
            v  = x(~isnan(x));
            mu = mean(v);
            sd = std(v);
            newOut = ~isnan(x) & abs(x - mu) > k * sd;   % beyond k sigma
            if ~any(newOut)
                break;                                   % converged
            end
            isOut(newOut, j) = true;
            x(newOut) = NaN;                             % remove and iterate
        end
    end
end
