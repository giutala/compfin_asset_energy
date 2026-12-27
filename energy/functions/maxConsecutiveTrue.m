function L = maxConsecutiveTrue(mask)
%MAXCONSECUTIVETRUE Length of the longest run of consecutive true values, column by column.
%
%   L = maxConsecutiveTrue(mask)
%
%   Example: applied to isnan(prices) it gives, for each contract, the longest
%   sequence of consecutive trading days without a quotation. Long gaps are
%   more harmful than isolated ones because they remove whole periods.

    [nObs, nC] = size(mask);
    L = zeros(1, nC);
    for j = 1:nC
        run = 0;
        for t = 1:nObs
            if mask(t, j)
                run = run + 1;
                L(j) = max(L(j), run);
            else
                run = 0;
            end
        end
    end
end
