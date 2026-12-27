function T = productQuality(P, R, labels, country, type, h, dt, q)
%PRODUCTQUALITY Availability and quality of each quoted product in the calibration window (choice C2).
%
%   T = productQuality(P, R, labels, country, type, h, dt, q)
%
%   The products used for the curve are chosen on the data that enter the
%   calibration (Step 3 window), not on the whole decade: a product that was
%   illiquid in 2015-2020 can be well quoted today, and vice versa.
%   Measures, all computed on the rows passed in (the window):
%     PctMissing      % of days without a quote (availability)
%     ACF1            lag-1 autocorrelation of the clean daily returns
%                     (strongly negative = bounce of noisy settlements)
%     VR              variance ratio VR(q) (about 1 for independent increments)
%     AnnVol          annualised volatility of the clean daily returns
%     VolVsNeighbours volatility / mean volatility of the neighbouring
%                     products of the same market and type (h-1, h+1):
%                     an isolated peak points to a noisy series
%
%   Inputs : P [n x nC] clean prices, R [n x nC] clean returns (rows of the
%            window); labels, country, type, h contract descriptors;
%            dt year fraction of a day; q horizon of the variance ratio
%   Output : table with one row per product

    nC = numel(labels);
    pctMiss = 100 * mean(isnan(P), 1)';
    acf1 = NaN(nC, 1);
    vr   = NaN(nC, 1);
    vol  = NaN(nC, 1);
    for j = 1:nC
        x = R(:, j);
        if sum(~isnan(x)) < 3
            continue;
        end
        a = sampleACF(x, 1);
        acf1(j) = a(1);
        vr(j)   = varianceRatio(x, q);
        vol(j)  = std(x(~isnan(x))) / sqrt(dt);
    end
    volNb = NaN(nC, 1);
    for j = 1:nC
        nb = strcmp(country, country{j}) & type == type(j) & abs(h - h(j)) == 1;
        volNb(j) = vol(j) / mean(vol(nb), 'omitnan');
    end
    T = table(pctMiss, acf1, vr, vol, volNb, 'RowNames', labels, 'VariableNames', ...
        {'PctMissing', 'ACF1', 'VR', 'AnnVol', 'VolVsNeighbours'});
end
