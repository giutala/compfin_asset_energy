function m = averageCorrelation(C, a, b)
%AVERAGECORRELATION Average correlation between two groups of assets.
%
%   m = averageCorrelation(C, a, b)
%
%   Mean of C(a, b); when the two selections coincide only the distinct
%   pairs (upper triangle, diagonal excluded) are averaged.
%
%   Inputs : C [N x N] correlation matrix; a, b logical [1 x N] selections
%   Output : m scalar

    block = C(a, b);
    if isequal(a, b)
        block = block(triu(true(size(block)), 1));
    end
    m = mean(block(:));
end
