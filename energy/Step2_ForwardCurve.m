%% =========================================================================
%  STEP 2 - MONTHLY FORWARD CURVE (G&S Sec. 4.1.1) AND ITS STATISTICAL ANALYSIS
%  Computational Finance 2026-2027 - Energy finance project
%
%  GOAL OF THIS STEP
%  -----------------
%  The market quotes products with different, overlapping delivery periods
%  (months, quarters, years) and the series are rolling (Mc1 changes contract
%  every month). The model of G&S (Sec. 3.3) is written for FIXED-DELIVERY
%  MONTHLY products F_Mh(t, T): the month that starts h months after t.
%  G&S (Sec. 4.1) therefore:
%    1) build, every day, a step-wise monthly forward curve that reprices
%       exactly all the quoted products (no-arbitrage), solving a linear
%       system (Sec. 4.1.1, Fig. 11-12);
%    2) read from that curve the monthly products F_M1 ... F_MH;
%    3) compute their log-returns, remove the "fake spikes" created by the
%       construction, filter the outliers, and use them for the PCA.
%  Working with products of one granularity "leads to cleaner analysis and
%  easier coding" (G&S end of Sec. 4.1) and gives the same number of
%  relevant factors as the raw data (G&S Fig. 13).
%
%  Horizon: H = 24 months, as in G&S Sec. 5. This is also what the project
%  needs: from t0 = Nov-2025 the chooser option is written on the April-2027
%  forward (h = 17) and the swing option on the spot of November 2027 (24
%  months ahead), whose dynamics (G&S eq. 12) uses the volatilities of the
%  monthly products up to that horizon.
%
%  IMPLEMENTATION CHOICES (labels of the report, Sec. 4 and 10)
%    C2  products chosen on availability and quality IN THE CALIBRATION
%        WINDOW (not on the whole decade); the curve of t0, input of the
%        pricing, uses every product quoted at t0;
%    C3  months implied by differences take the return of the product that
%        contains them ('cover'); the residual return of the curve value,
%        the literal reading of G&S, is kept as an option;
%    C4  no filling of missing quotes for the returns (prm.maxFillGap = 0).
%
%  INPUT : results/step1_cleanData.mat  (clean prices of Step 1)
%  OUTPUT: results/step2_forwardCurve.mat, results/figures/step2_*.png,
%          results/tables/step2_*.csv
%  =========================================================================

%% 0. SETUP ----------------------------------------------------------------
clearvars; close all; clc;

rootDir = fileparts(mfilename('fullpath'));
if isempty(rootDir)
    rootDir = pwd;
end
addpath(fullfile(rootDir, 'functions'));
[resDir, figDir, tabDir] = projectFolders(rootDir);   % results/ unless a driver redirects it

% Results of Step 1 (run Step1_DataAnalysis.m first if the file is missing).
s1file = fullfile(resDir, 'step1_cleanData.mat');
if ~exist(s1file, 'file')
    error('Step2:missingStep1', 'Run Step1_DataAnalysis.m first (%s not found).', s1file);
end
load(s1file, 'step1');

% ---------------- Parameters ---------------------------------------------
prm.H          = 24;   % monthly forwards F_M1 ... F_M24 (G&S Sec. 5)
prm.maxFillGap = 0;    % max consecutive missing days filled for the returns (C4;
                       % 5 in the literal implementation of the report, Sec. 10)
prm.t0FillGap  = 5;    % curve of t0 only (levels): last quote of the past 5 days
prm.priceDate  = datetime(2025, 11, 4);   % quotes used as information at t0:
                                          % last settlement before 05-Nov-2025
% Dates shared by Steps 3-5: set only here and read from the saved results.
prm.t0              = datetime(2025, 11, 5);   % valuation date, used in Steps 4-5
prm.chooserDelivery = datetime(2027, 4, 1);    % delivery month of the chooser (Step 4, Sec. 1)
prm.residualReturns = 'cover';   % C3: 'cover' (containing product) | 'residual' (literal G&S)
% Products used for the curve (C2):
%   'list'   -> prm.excludedProducts (default, criteria in Sec. 1);
%   'window' -> automatic rule on the calibration window (thresholds below);
%   'sample' -> missing on more than 40% of the days of the whole sample
%               (literal implementation of the report, Sec. 10).
prm.productSelection = 'list';
prm.excludedProducts = {'FR M3', 'FR M4', 'FR Q3', 'FR Q4', 'FR Y3'};
prm.maxMissWindow    = 0.40;        % 'window' rule: at most 40% of the days missing
prm.vrBand           = [0.8 1.25];  % 'window' rule: variance ratio inside the band
prm.maxAbsAcf1       = 0.2;         % 'window' rule: |ACF(1)| at most this
prm.qQuality         = step1.prm.qSync;               % horizon of the variance ratio
prm.calibStart       = step1.prm.regimes(end).start;  % window of Step 3 (01-Jul-2023)
prm.dates2plot = [datetime(2020, 4, 1), prm.priceDate];      % G&S Fig. 12 date and t0
prm.focusH     = [1 6 12];                                   % buckets used in the figures
% Same choices as Step 1, for consistency:
prm.dt       = step1.prm.dt;        % 1/252
prm.zWindow  = step1.prm.zWindow;   % local robust filter
prm.zMinObs  = step1.prm.zMinObs;
prm.k        = step1.prm.k;
prm.maxLag   = step1.prm.maxLag;
prm.lbLags   = step1.prm.lbLags;
prm.volWindow  = step1.prm.volWindow;
prm.volMinFrac = step1.prm.volMinFrac;
prm.minAvail   = step1.prm.minAvail;  % liquidity threshold defined in Step 1
prm.regimes    = step1.prm.regimes;
prm = applyOverrides(prm, 'step2');      % no effect unless set by runRobustness.m
if prm.t0 <= prm.priceDate
    error('Step2:t0', 'The valuation date t0 must follow priceDate (the quotes known at t0).');
end

dt      = prm.dt;
H       = prm.H;
dates   = step1.dates;
labels  = step1.labels;
country = step1.country;
type    = step1.type;
hC      = step1.h;
nObs    = numel(dates);
nC      = numel(labels);
countries = {'DE', 'FR'};
idx2date  = @(k) datetime(floor(k / 12), mod(k, 12) + 1, 1);   % month index -> date

fprintf('==================== STEP 2: MONTHLY FORWARD CURVE ====================\n');

t0 = find(dates == prm.priceDate);
if isempty(t0)
    error('Step2:priceDate', 'No quotes on the price date %s.', char(prm.priceDate, 'dd-MMM-yyyy'));
end

%% 1. PRODUCTS USED TO BUILD THE CURVE -------------------------------------
% Starting point: the CLEAN prices of Step 1 (non-positive values, glitch
% day and bad ticks already removed).
%
% 1.1 Exclusion of illiquid or noisy contracts (C2). Products whose quotes
% appear and disappear from one day to the next, or whose settlements are
% noisy, damage the curve: when their quotes are stale, mixing them with
% fresh quotes of overlapping products creates spurious implied months, and
% their noise enters the covariance of Step 3. Their information is not
% lost: their delivery periods are still priced by the quarterly/yearly
% products that contain them.
% The choice is made on the data that enter the calibration, i.e. the window
% of Step 3, not on the whole decade: DE M4, for example, is missing on 38%
% of the window days and is quoted at t0, but a rule on the whole sample
% would exclude it. Criteria, in the window: availability (missing days) and
% quality (ACF(1), variance ratio, volatility against the neighbouring
% products), see productQuality. Default: all DE products; FR without M4,
% Q4, Y3 (missing on half of the days or more), Q3 (noisy: VR(5) well
% below 1) and M3 (missing on about a third of the days: a judgement call,
% the automatic 'window' rule would keep it; runRobustness.m measures its
% effect). The table shows the outcome of the automatic rule next to the
% selection used.
inWin   = dates >= prm.calibStart & dates <= prm.priceDate;
qualTab = productQuality(step1.P(inWin, :), step1.Rclean(inWin, :), labels, country, ...
    type, hC, prm.dt, prm.qQuality);
passRule = qualTab.PctMissing <= 100 * prm.maxMissWindow & ...
    qualTab.VR >= prm.vrBand(1) & qualTab.VR <= prm.vrBand(2) & abs(qualTab.ACF1) <= prm.maxAbsAcf1;
switch prm.productSelection
    case 'list'
        unknown = setdiff(prm.excludedProducts, labels);
        if ~isempty(unknown)
            error('Step2:excludedProducts', 'Unknown products: %s', strjoin(unknown, ', '));
        end
        excluded = ismember(labels, prm.excludedProducts);
    case 'window'
        excluded = ~passRule';
    case 'sample'
        excluded = 100 * mean(isnan(step1.Praw), 1) > 100 * (1 - prm.minAvail);
    otherwise
        error('Step2:productSelection', 'Unknown productSelection "%s".', prm.productSelection);
end
qualTab.PassWindowRule = passRule;
qualTab.Excluded       = excluded';
fprintf('Product quality in the calibration window (%s - %s):\n', ...
    char(prm.calibStart, 'dd-MMM-yyyy'), char(prm.priceDate, 'dd-MMM-yyyy'));
disp(qualTab);
writetable(qualTab, fullfile(tabDir, 'step2_product_quality.csv'), 'WriteRowNames', true);
fprintf('Products excluded (selection ''%s''): %s\n', prm.productSelection, strjoin(labels(excluded), ', '));

% 1.2 Short gaps of the remaining products can be filled with the last
% quote (at most prm.maxFillGap days, never across a roll, see
% fillShortGaps). C4: the default is NO filling. On the intermittent FR
% series a filled gap produces zero returns followed by a catch-up return
% that is not synchronous with DE, which lowers the DE-FR covariance. With
% the 'cover' returns (C3) the days on which a product is missing are
% covered by the product that contains it, so filling is no longer needed
% to keep the sample; the covariance of Step 3 is estimated pairwise.
[Pfill, isFilled] = fillShortGaps(step1.P, step1.isRoll, prm.maxFillGap);
Puse = Pfill;
Puse(:, excluded) = NaN;
fillTab = table(100 * mean(isnan(step1.P), 1)', 100 * mean(isFilled, 1)', ...
    100 * mean(isnan(Pfill), 1)', excluded', 'RowNames', labels, 'VariableNames', ...
    {'PctMissing_clean', 'PctFilled', 'PctMissing_afterFill', 'Excluded'});
disp(fillTab);
writetable(fillTab, fullfile(tabDir, 'step2_products_used.csv'), 'WriteRowNames', true);

%% 2. DAILY CURVE CONSTRUCTION ---------------------------------------------
% For each country and each trading day: redundant products removed,
% elementary intervals, linear system, minimum-deviation solution (see
% buildMonthlyCurve for all the details of Sec. 4.1.1).
panels = struct();
for c = 1:2
    cols = strcmp(country, countries{c});
    tic;
    panels.(countries{c}) = buildForwardPanel(Puse(:, cols), dates, type(cols), hC(cols), H);
    panels.(countries{c}).cols = find(cols);     % columns of the products in step1 order
    fprintf('Curve %s built for %d days in %.1f s\n', countries{c}, nObs, toc);
end

%% 3. CHECKS ON THE CURVES -------------------------------------------------
% (a) no-arbitrage: every non-redundant quoted product must be repriced
%     exactly by the curve (max residual ~ machine precision);
% (b) under-determined days handled by the minimum-deviation rule;
% (c) non-positive implied months;
% (d) coverage of the 24 months;
% (e) consistency of the market quotes: gap between a redundant product and
%     the average of the finer products that cover it. These gaps are
%     why redundant products must be removed: keeping them would make the
%     system inconsistent (no exact solution).
fprintf('\n---------- Checks ----------\n');
for c = 1:2
    pn = panels.(countries{c});
    fprintf('%s: max no-arbitrage residual %.2e EUR/MWh | under-determined days %d | non-positive values %d\n', ...
        countries{c}, max(pn.maxRes, [], 'omitnan'), sum(pn.underdet), sum(pn.nonPositive(:)));
    covPct = 100 * mean(~isnan(pn.F(:, 1:H)), 1);
    fprintf('    coverage of F_Mh: min %.1f%% (h = %d), mean %.1f%%\n', ...
        min(covPct), find(covPct == min(covPct), 1), mean(covPct));
end

% Quote-consistency table, by type of the redundant product.
gapRows = {};
gapVals = [];
for c = 1:2
    pn = panels.(countries{c});
    for tp = 'QY'
        jj = find(type(pn.cols) == tp);
        g = pn.redGap(:, jj);
        g = 100 * g(~isnan(g));
        if isempty(g), continue; end
        gapRows{end+1, 1} = sprintf('%s %s', countries{c}, tp);           %#ok<SAGROW>
        ga = sort(abs(g));                                             % empirical 95% quantile
        gapVals(end+1, :) = [numel(g), median(ga), ga(ceil(0.95 * numel(ga))), max(ga)]; %#ok<SAGROW>
    end
end
gapTab = array2table(gapVals, 'RowNames', gapRows, 'VariableNames', ...
    {'NumRemoved', 'MedianAbsGapPct', 'P95AbsGapPct', 'MaxAbsGapPct'});
fprintf('Redundant products removed and gap quoted vs implied (%%):\n');
disp(gapTab);
writetable(gapTab, fullfile(tabDir, 'step2_redundant_gaps.csv'), 'WriteRowNames', true);

%% 4. EXAMPLES OF CURVES (G&S Fig. 12) ------------------------------------
% Black: reconstructed monthly curve. Coloured segments: quoted products
% over their delivery period (green = used, red dashed = removed as
% redundant, grey dotted = excluded for low liquidity).
fig = figure('Name', 'Monthly curves', 'Position', [80 80 1200 750]);
sp = 0;
for d = 1:numel(prm.dates2plot)
    t = find(dates <= prm.dates2plot(d), 1, 'last');    % last trading day on or before
    for c = 1:2
        sp = sp + 1;
        pn = panels.(countries{c});
        subplot(numel(prm.dates2plot), 2, sp); hold on; grid on;
        mIdx = pn.curIdx(t) + (1:H);
        xs   = idx2date([mIdx, mIdx(end) + 1]);        % month boundaries
        xx   = reshape([xs(1:end-1); xs(2:end)], 1, []);  % step function: each month is a
        yy   = reshape([pn.F(t, 1:H); pn.F(t, 1:H)], 1, []); % horizontal segment
        plot(xx, yy, 'k', 'LineWidth', 2);
        for jj = 1:numel(pn.cols)
            j  = pn.cols(jj);
            pj = Pfill(t, j);
            if isnan(pj) || pn.sIdx(t, jj) > mIdx(end), continue; end
            x0 = idx2date(pn.sIdx(t, jj));
            x1 = idx2date(min(pn.eIdx(t, jj), mIdx(end)) + 1);
            if excluded(j)
                plot([x0 x1], [pj pj], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5);
            elseif pn.isRed(t, jj)
                plot([x0 x1], [pj pj], 'r--', 'LineWidth', 1.5);
            else
                plot([x0 x1], [pj pj], 'g-', 'LineWidth', 1);
            end
        end
        ylabel('EUR/MWh');
        title(sprintf('%s monthly curve on %s', countries{c}, char(dates(t), 'dd-MMM-yyyy')));
    end
end
saveFigure(fig, figDir, 'step2_curve_examples');

% Curve of t0, printed: input of the pricing in Steps 4-5 (C2). The level of
% the curve uses EVERY product quoted at t0, also those excluded from the
% calibration (e.g. DE M4 = March 2026): excluding a product is a choice
% about the quality of its RETURNS, while its quote is still the best
% information on the level. A product not quoted on the price date takes its
% last quote of the previous prm.t0FillGap days (never across a roll).
Pt0 = fillShortGaps(step1.P, step1.isRoll, prm.t0FillGap);
[sIdx0, eIdx0, curIdx0] = deliveryPeriods(dates(t0), type, hC);
F0 = NaN(H, 2);
isDer0 = false(H, 2);
for c = 1:2
    av  = strcmp(country, countries{c}) & ~isnan(Pt0(t0, :));
    out = buildMonthlyCurve(Pt0(t0, av), sIdx0(av), eIdx0(av), curIdx0, H);
    F0(:, c)     = out.F';
    isDer0(:, c) = out.isDerived';
end
if any(isnan(F0(:)))
    error('Step2:curveT0', 'The curve of t0 does not cover all the %d months.', H);
end
F0calib = [panels.DE.F(t0, 1:H); panels.FR.F(t0, 1:H)]';   % curve with the calibration products
deliv0  = idx2date(curIdx0 + (1:H))';
curveTab = table(deliv0, F0(:, 1), F0(:, 2), isDer0(:, 1), isDer0(:, 2), F0calib(:, 1), ...
    F0calib(:, 2), 'VariableNames', {'DeliveryMonth', 'DE_EURMWh', 'FR_EURMWh', ...
    'DE_derived', 'FR_derived', 'DE_calibProducts', 'FR_calibProducts'});
fprintf('\nMonthly forward curve at t0 (%s):\n', char(dates(t0), 'dd-MMM-yyyy'));
disp(curveTab);
writetable(curveTab, fullfile(tabDir, 'step2_curve_t0.csv'));

%% 5. RETURNS OF THE MONTHLY FORWARDS, FAKE SPIKES AND OUTLIERS -------------
% 5.1 Same-delivery log-returns (see fixedDeliveryReturns). C3: with
%     prm.residualReturns = 'cover' a month implied by differences takes the
%     return of the finest quoted product containing it; 'residual' takes
%     the return of the curve value (resolution changes removed).
% 5.2 Outliers: same local robust filter as Step 1 (|z| > 5 w.r.t. a 61-day
%     moving median/MAD), required by the Gaussian assumption (G&S Sec. 5).
labelsF = [arrayfun(@(k) sprintf('DE FM%02d', k), 1:H, 'UniformOutput', false), ...
           arrayfun(@(k) sprintf('FR FM%02d', k), 1:H, 'UniformOutput', false)];
Fm      = [panels.DE.F(:, 1:H), panels.FR.F(:, 1:H)];       % [nObs x 48] prices
Rraw    = NaN(nObs, 2 * H);
isFake  = false(nObs, 2 * H);
isDerR  = false(nObs, 2 * H);
for c = 1:2
    cc = (c - 1) * H + (1:H);
    [Rraw(:, cc), isFake(:, cc), isDerR(:, cc)] = ...
        fixedDeliveryReturns(panels.(countries{c}), prm.residualReturns);
end
[Z, ~, nFb] = robustZScore(Rraw, prm.zWindow, prm.zMinObs);
isOut  = abs(Z) > prm.k;
Rclean = Rraw;
Rclean(isOut) = NaN;

nValidPrice = sum(~isnan(Fm(2:end, :)) & ~isnan(Fm(1:end-1, :)), 1);
retTab = table(100 * mean(~isnan(Rraw), 1)', 100 * sum(isFake, 1)' ./ max(nValidPrice, 1)', ...
    100 * sum(isOut, 1)' ./ max(sum(~isnan(Rraw), 1), 1)', ...
    100 * sum(isDerR & ~isnan(Rclean), 1)' ./ max(sum(~isnan(Rclean), 1), 1)', ...
    'RowNames', labelsF, 'VariableNames', ...
    {'PctDaysWithReturn', 'PctFakeRemoved', 'PctOutliers', 'PctDerivedValues'});
fprintf('\nReturns of the monthly forwards:\n');
disp(retTab);
writetable(retTab, fullfile(tabDir, 'step2_returns_availability.csv'), 'WriteRowNames', true);
rowsAll = all(~isnan(Rclean), 2);
fprintf('Fake returns removed: %d (%.1f%%); outliers removed: %d (%.2f%%)\n', ...
    sum(isFake(:)), 100 * sum(isFake(:)) / sum(~isnan(Rraw(:)) | isFake(:)), ...
    sum(isOut(:)), 100 * sum(isOut(:)) / sum(~isnan(Rraw(:))));
fprintf(['Robust scale re-estimated on non-zero returns for %d returns (windows with\n' ...
         '  > 50%% zero returns from stale/filled quotes, see robustZScore)\n'], nFb);
fprintf('Days with all %d returns available (input of a joint PCA): %d\n', 2 * H, sum(rowsAll));

% Sanity check: F_M1 is the front month, so on days when it is priced
% directly by Mc1 its return must coincide with the Mc1 return of Step 1.
for c = 1:2
    a = Rclean(:, (c - 1) * H + 1);
    b = step1.Rclean(:, strcmp(labels, [countries{c} ' M1']));
    ok = ~isnan(a) & ~isnan(b);
    cc = corrcoef(a(ok), b(ok));
    fprintf('Check: corr(%s FM01, %s M1 of Step 1) = %.4f on %d common days\n', ...
        countries{c}, countries{c}, cc(1, 2), sum(ok));
end

%% 6. SAVE -----------------------------------------------------------------
step2.dates      = dates;
step2.H          = H;
step2.labels     = labelsF;
step2.F          = Fm;                         % monthly forwards [nObs x 2H]
step2.Rraw       = Rraw;                       % returns before outlier filter
step2.Rclean     = Rclean;                     % INPUT OF THE PCA (Step 3)
step2.isFake     = isFake;
step2.isOutlier  = isOut;
step2.isDerived  = isDerR;
step2.curIdx     = panels.DE.curIdx;           % month of each trading day
step2.F0         = F0;                         % curve at t0 [H x 2] (DE, FR), all products
step2.F0calib    = F0calib;                    % curve at t0 with the calibration products only
step2.deliv0     = deliv0;                     % delivery months of F0
step2.t0         = dates(t0);
step2.panels     = panels;                     % full construction details
step2.excluded   = labels(excluded);
step2.quality    = qualTab;
step2.prm        = prm;
save(fullfile(resDir, 'step2_forwardCurve.mat'), 'step2');
fprintf('Saved results/step2_forwardCurve.mat\n');

%% 7. STATISTICAL ANALYSIS OF THE MONTHLY FORWARDS --------------------------
% Same properties tested in Step 1 (B1-B4), now on F_M1 ... F_M24.
fprintf('\n==================== STEP 2: STATISTICS ====================\n');
iFocus = [prm.focusH, H + prm.focusH];         % DE and FR buckets of the figures
regStart = [prm.regimes.start];
regStop  = [prm.regimes.stop];
nReg     = numel(prm.regimes);

%% 7.1 Price history of selected monthly forwards ---------------------------
fig = figure('Name', 'Monthly forwards', 'Position', [100 100 1100 600]);
for c = 1:2
    subplot(2, 1, c);
    semilogy(dates, Fm(:, (c - 1) * H + [1 6 12 24])); grid on; hold on;
    for r = 2:nReg, xline(regStart(r), 'k--', 'HandleVisibility', 'off'); end
    legend(labelsF((c - 1) * H + [1 6 12 24]), 'Location', 'northwest');
    ylabel('EUR/MWh');
    title(sprintf('%s fixed-delivery monthly forwards', countries{c}));
end
saveFigure(fig, figDir, 'step2_forwards');

%% 7.2 Descriptive statistics -------------------------------------------------
statF = descriptiveStats(Rclean, labelsF, dt);
fprintf('Descriptive statistics of clean daily log-returns of F_Mh:\n');
disp(statF);
writetable(statF, fullfile(tabDir, 'step2_descriptive.csv'), 'WriteRowNames', true);

%% 7.3 Volatility term structure (Samuelson effect) --------------------------
% The model needs one volatility level per time to delivery h (step-wise
% sigma, G&S Sec. 3.2-3.3; market volatilities of G&S Fig. 15). We show:
%   - all clean returns;
%   - only returns of months priced DIRECTLY by a quoted product (not
%     implied by differences). With 'residual' returns, values implied by
%     differences (e.g. a quarter minus two monthly quotes) inherit the noise
%     of several non-synchronous settlements, amplified by the weights, so
%     they are more volatile (with 'residual' returns: bumps at DE h = 4,
%     FR h = 11-14). With 'cover' returns (C3) they take the return of the
%     containing product and the two curves should be close.
%   - the post-crisis regime (most relevant for t0 = Nov-2025).
volAll = statF.AnnVol;
volDir = NaN(2 * H, 1);
volPost = NaN(2 * H, 1);
rowsPost = dates >= regStart(nReg) & dates <= regStop(nReg);
for j = 1:2 * H
    x = Rclean(~isDerR(:, j), j);
    volDir(j)  = std(x(~isnan(x))) / sqrt(dt);
    x = Rclean(rowsPost, j);
    volPost(j) = std(x(~isnan(x))) / sqrt(dt);
end
fig = figure('Name', 'Volatility term structure', 'Position', [100 100 1100 420]);
for c = 1:2
    cc = (c - 1) * H + (1:H);
    subplot(1, 2, c);
    plot(1:H, 100 * volAll(cc), 'k-o', 1:H, 100 * volDir(cc), 'b-s', ...
         1:H, 100 * volPost(cc), 'r-^', 'MarkerSize', 4); grid on;
    xlabel('h (months to delivery)'); ylabel('annualised volatility (%)');
    legend('all returns', 'directly quoted months only', prm.regimes(nReg).name, 'Location', 'northeast');
    title(sprintf('%s: volatility of F_{Mh}', countries{c}));
end
saveFigure(fig, figDir, 'step2_vol_term_structure');
volTab = table((1:H)', 100 * volAll(1:H), 100 * volDir(1:H), 100 * volPost(1:H), ...
    100 * volAll(H+1:end), 100 * volDir(H+1:end), 100 * volPost(H+1:end), 'VariableNames', ...
    {'h', 'DE_all', 'DE_direct', 'DE_post', 'FR_all', 'FR_direct', 'FR_post'});
disp(volTab);
writetable(volTab, fullfile(tabDir, 'step2_vol_term_structure.csv'));

%% 7.4 Correlation surfaces (G&S Fig. 2 / Fig. 17) ---------------------------
C = corrcoef(Rclean, 'Rows', 'pairwise');
fig = figure('Name', 'Correlation surfaces', 'Position', [80 80 1300 420]);
blocks = {1:H, 1:H, 'DE - DE'; H+1:2*H, H+1:2*H, 'FR - FR'; 1:H, H+1:2*H, 'DE - FR'};
for b = 1:3
    subplot(1, 3, b);
    surf(1:H, 1:H, C(blocks{b, 1}, blocks{b, 2}));
    xlabel('h'); ylabel('h'); zlabel('\rho'); zlim([0 1]); caxis([0 1]);
    title(['Correlation ' blocks{b, 3}]); view(-35, 30);
end
saveFigure(fig, figDir, 'step2_correlation_surfaces');
writetable(array2table(C, 'RowNames', labelsF, 'VariableNames', matlab.lang.makeValidName(labelsF)), ...
    fullfile(tabDir, 'step2_correlation.csv'), 'WriteRowNames', true);
crossDiag = diag(C(1:H, H+1:2*H));
fprintf('DE-FR correlation for the same h: median %.2f (min %.2f at h = %d, max %.2f at h = %d)\n', ...
    median(crossDiag), min(crossDiag), find(crossDiag == min(crossDiag), 1), ...
    max(crossDiag), find(crossDiag == max(crossDiag), 1));
fprintf('Correlation between neighbouring maturities (h, h+1): median DE %.2f, FR %.2f\n', ...
    median(diag(C(1:H-1, 2:H))), median(diag(C(H+1:2*H-1, H+2:2*H))));

% Indicative eigenvalue analysis on the days with all 48 returns (the
% actual PCA, with the choice of the number of factors, is Step 3).
if sum(rowsAll) <= 2 * H
    error('Step2:fewCompleteDays', 'Only %d days with all %d returns: preview PCA not meaningful.', ...
        sum(rowsAll), 2 * H);
end
ev = sort(eig(cov(Rclean(rowsAll, :))), 'descend');
share = cumsum(ev) / sum(ev);
fprintf('Preview PCA (covariance of daily returns, %d complete days): 1 factor %.0f%%, 3 factors %.0f%%, 10 factors %.0f%%\n', ...
    sum(rowsAll), 100 * share(1), 100 * share(3), 100 * share(10));
fprintf('   factors needed for 90%% / 95%% / 99%% of the variance: %d / %d / %d\n', ...
    find(share >= 0.90, 1), find(share >= 0.95, 1), find(share >= 0.99, 1));

%% 7.5 Autocorrelation ----------------------------------------------------------
[acfAll, band, ~, LBp] = acfLjungBox(Rclean, prm.maxLag, prm.lbLags);
acf1 = acfAll(1, :)';
acfTab = table(acf1, band, LBp(:, 1), LBp(:, 2), 'RowNames', labelsF, ...
    'VariableNames', {'ACF1', 'Band95', 'LB_p10', 'LB_p20'});
writetable(acfTab, fullfile(tabDir, 'step2_acf_ljungbox.csv'), 'WriteRowNames', true);
fig = plotACFGrid(acfAll, band, iFocus, labelsF, 'ACF log-returns', 'ACF monthly forwards');
saveFigure(fig, figDir, 'step2_acf');

%% 7.6 Distribution -------------------------------------------------------------
[fig1, fig2, fig3] = plotReturnDistributions(Rclean, iFocus, labelsF, statF, 'Step 2');
close(fig2);                                  % the log-density adds nothing here
saveFigure(fig1, figDir, 'step2_densities');
saveFigure(fig3, figDir, 'step2_qqplots');

%% 7.7 Time-varying volatility ------------------------------------------------
volRoll = rollingVolatility(Rclean, prm.volWindow, prm.volMinFrac, dt);
fig = figure('Name', 'Rolling vol monthly forwards', 'Position', [100 100 1100 600]);
for c = 1:2
    subplot(2, 1, c);
    plot(dates, 100 * volRoll(:, (c - 1) * H + prm.focusH)); grid on; hold on;
    for r = 2:nReg, xline(regStart(r), 'k--', 'HandleVisibility', 'off'); end
    legend(labelsF((c - 1) * H + prm.focusH), 'Location', 'northwest');
    ylabel('annualised vol (%)');
    title(sprintf('%s: %d-day rolling volatility', countries{c}, prm.volWindow));
end
saveFigure(fig, figDir, 'step2_rolling_volatility');
[~, ~, ~, mlp] = acfLjungBox(Rclean.^2, prm.maxLag, prm.lbLags(end));   % McLeod-Li
volRegF = NaN(2 * H, nReg);
for r = 1:nReg
    rows = dates >= regStart(r) & dates <= regStop(r);
    sr = descriptiveStats(Rclean(rows, :), labelsF, dt);
    volRegF(:, r) = sr.AnnVol;
end
regTab = array2table(100 * volRegF, 'RowNames', labelsF, ...
    'VariableNames', strcat('AnnVolPct_', {prm.regimes.name}));
writetable(regTab, fullfile(tabDir, 'step2_regimes.csv'), 'WriteRowNames', true);

%% 8. SUMMARY ----------------------------------------------------------------
fprintf('\n==================== STEP 2: SUMMARY ====================\n');
fprintf(['[Curve] Built every day for DE and FR, max residual %.1e EUR/MWh: all used quotes are\n' ...
         '        repriced exactly (no arbitrage). Redundant products removed as in G&S.\n'], ...
    max([panels.DE.maxRes; panels.FR.maxRes], [], 'omitnan'));
fprintf(['[Returns] %d days with all 48 monthly returns. Fake returns from resolution changes\n' ...
         '        removed (%.1f%%), outliers removed (%.2f%%).\n'], sum(rowsAll), ...
    100 * sum(isFake(:)) / sum(~isnan(Rraw(:)) | isFake(:)), 100 * sum(isOut(:)) / sum(~isnan(Rraw(:))));
fprintf('[B1] Neighbouring maturities correlation (median) DE %.2f / FR %.2f; DE-FR same h %.2f;\n', ...
    median(diag(C(1:H-1, 2:H))), median(diag(C(H+1:2*H-1, H+2:2*H))), median(crossDiag));
fprintf('     preview: %d factors for 90%% and %d for 95%% of the variance (Step 3).\n', ...
    find(share >= 0.90, 1), find(share >= 0.95, 1));
fprintf('[B2] Median ACF(1) %+.3f; Ljung-Box(20) rejects for %d of %d forwards.\n', ...
    median(acf1), sum(LBp(:, 2) < 0.05), 2 * H);
fprintf('[B3] Jarque-Bera rejects normality for %d of %d; excess kurtosis median %.1f.\n', ...
    sum(statF.pJB < 0.01), 2 * H, median(statF.ExKurt));
fprintf(['[B4] Volatility front vs back: DE %.0f%% -> %.0f%%, FR %.0f%% -> %.0f%% (h = 1 -> %d):\n' ...
         '     Samuelson effect. Compare all vs directly quoted months for the implied buckets.\n' ...
         '     McLeod-Li rejects for %d of %d forwards (volatility clustering).\n'], ...
    100 * volAll(1), 100 * volAll(H), 100 * volAll(H + 1), 100 * volAll(2 * H), H, sum(mlp < 0.05), 2 * H);
fprintf('\nStep 2 completed.\n');
