%% =========================================================================
%  STEP 1 - DATA CLEANING AND STATISTICAL ANALYSIS
%  Computational Finance 2026-2027 - Energy finance project
%  "Multi-commodity curves, PCA calibration and pricing" (DE / FR power)
%
%  Reference: M. Gardini, E. Santilli (2023), "A Heath-Jarrow-Morton
%  framework for energy markets: a pragmatic approach" (hereafter G&S).
%
%  GOAL OF THIS STEP
%  -----------------
%  The model of G&S (Sec. 3) describes each fixed-delivery forward with a
%  multi-factor geometric Brownian motion with deterministic, step-wise
%  volatility, and reduces the number of factors with a PCA. Before
%  building the monthly curve (Step 2) and calibrating (Step 3) we must:
%
%    A) CLEAN the raw dataset:
%       A1. integrity checks (dates, missing values, stale quotes)
%       A2. non-positive prices
%       A3. roll jumps of the rolling contract series (Mc1, Qc1, Yc1, ...)
%       A4. data errors: whole-row glitches and isolated bad ticks
%       A5. outliers in the returns (filter consistent with the Gaussian
%           assumption, as suggested in G&S Sec. 5)
%       A6. missing values policy
%
%    B) VERIFY the properties that make the G&S approach appropriate (Sec. 2):
%       B1. strong correlation of log-returns across maturities and
%           countries  -> few random factors are enough (PCA, Step 3)
%       B2. no autocorrelation of log-returns (ACF, Ljung-Box) -> independent
%           increments, required by the Brownian (Levy) dynamics
%       B3. distribution: normality, skewness, fat tails -> G&S assume
%           Gaussian log-returns while knowing they are not
%       B4. time-varying volatility (clustering, regimes) and Samuelson
%           effect (volatility decreasing with time to delivery)
%       B5. synchronous quotes without microstructure noise: variance
%           ratio and DE-FR lead-lag correlations -> the daily
%           covariance estimates dt*sigma*sigma' only if this holds
%
%  OUTPUT
%  ------
%  results/step1_cleanData.mat  cleaned prices and returns used in Step 2-3
%  results/figures/*.png        figures for the report
%  results/tables/*.csv         tables for the report
%
%  Toolboxes: only base MATLAB (R2019b or later is recommended for xline,
%  heatmap, exportgraphics). Statistical tests are coded in /functions.
%  =========================================================================

%% 0. SETUP ----------------------------------------------------------------
clearvars; close all; clc;

% Project folders. mfilename gives the path of this script, so the code
% works from any current folder. Fallback to pwd if run by selection.
rootDir = fileparts(mfilename('fullpath'));
if isempty(rootDir)
    rootDir = pwd;
end
addpath(fullfile(rootDir, 'functions'));
[resDir, figDir, tabDir] = projectFolders(rootDir);   % results/ unless a driver redirects it

% ---------------- Parameters (all choices are collected here) ------------
prm.dataFile      = fullfile(rootDir, 'data', 'power_DE_FR.csv');
prm.valuationDate = datetime(2025, 11, 5);  % "today" according to the project text
prm.dt            = 1/252;  % year fraction of one trading day (G&S use 1/252 in Sec. 3.6)

% Local robust filter (used for bad ticks, glitch days and outliers)
prm.zWindow  = 61;    % centred window of ~3 trading months: long enough for a
                      % stable median/MAD, short enough to follow the regimes
prm.zMinObs  = 20;    % minimum valid returns in the window to compute a z-score
prm.k        = 5;     % threshold on |robust z|. Under normality P(|Z|>5) ~ 6e-7,
                      % i.e. virtually no false positives: we only want to catch
                      % errors and truly extreme events, not ordinary fat tails
prm.revTol   = 0.25;  % "full reversal": |R_t + R_t+1| < 25% of the smaller move
prm.rowFracBig = 0.5; % glitch day: >= 50% of quoted contracts with |z| > k ...
prm.rowFracRev = 0.8; % ... and >= 80% of them reverting the next day
prm.minCand    = 2;   % ... computed on at least 2 contracts quoted on t+1
prm.idioTol    = 2;   % bad tick: median |z| of the rest of the market < 2

% Global filter of Cartea & Figueroa (only for comparison)
prm.kCartea = 3;

% Statistical analysis
prm.maxLag       = 20;      % ACF lags, as in G&S Fig. 3
prm.lbLags       = [10 20]; % Ljung-Box horizons (2 and 4 trading weeks)
prm.volWindow    = 60;      % rolling volatility window (~3 months)
prm.volMinFrac   = 0.7;     % at least 70% valid returns in the window
prm.corrWindow   = 250;     % rolling correlation window (~1 year)
prm.corrMinObs   = 150;     % minimum pairs in the window
prm.minAvail     = 0.60;    % contracts quoted on < 60% of days = low liquidity
prm.liquidFrac   = 0.80;    % contracts used for the eigenvalue preview
prm.focusLabels  = {'DE M1', 'DE Q1', 'DE Y1', 'FR M1', 'FR Q1', 'FR Y1'};
prm.qSync        = 5;       % horizon (trading days) of the variance ratio and of the
                            % multi-day DE-FR correlation, as the q of Step 3

% Market regimes (used to show that volatility is not constant). Boundaries
% follow the history of European energy prices: calm market until 2020,
% energy crisis from 2021 (post-Covid gas squeeze, then the war in Ukraine
% and the August 2022 peak), normalisation from mid-2023.
prm.regimes = struct( ...
    'name',  {'PreCrisis',          'Crisis',             'PostCrisis'}, ...
    'start', {datetime(2015,1,1),   datetime(2021,1,1),   datetime(2023,7,1)}, ...
    'stop',  {datetime(2020,12,31), datetime(2023,6,30),  datetime(2025,12,31)});
prm = applyOverrides(prm, 'step1');      % no effect unless set by runRobustness.m
nReg = numel(prm.regimes);

dt = prm.dt;

%% 1. LOAD THE DATA --------------------------------------------------------
% The csv has one row per trading day and one column per rolling contract:
% 4 monthly (Mc1..Mc4), 4 quarterly (Qc1..Qc4) and 3 yearly (Yc1..Yc3)
% base-load swaps for each country (DE, FR): 22 series in total.
data    = loadPowerData(prm.dataFile);
dates   = data.dates;
P0      = data.prices;      % raw prices, EUR/MWh
labels  = data.labels;      % e.g. 'DE M1'
country = data.country;     % 'DE' / 'FR'
type    = data.type;        % 'M' / 'Q' / 'Y'
[nObs, nC] = size(P0);

fprintf('==================== STEP 1: DATA ====================\n');
fprintf('Observations: %d trading days, from %s to %s\n', nObs, ...
    char(dates(1), 'dd-MMM-yyyy'), char(dates(end), 'dd-MMM-yyyy'));
fprintf('Contracts   : %d (%d DE, %d FR)\n', nC, ...
    sum(strcmp(country, 'DE')), sum(strcmp(country, 'FR')));

%% 2. INTEGRITY CHECKS (A1) ------------------------------------------------
fprintf('\n---------- A1. Integrity checks ----------\n');

% 2.1 Calendar. Settlement prices exist only on exchange trading days:
% weekend rows would be a data error. Gaps longer than 4 calendar days
% (more than a normal weekend) correspond to holidays (Christmas, Easter)
% and are not a problem: returns are defined between trading days.
nWeekend = sum(isweekend(dates));
gapDays  = days(diff(dates));
fprintf('Rows on weekends            : %d\n', nWeekend);
fprintf('Gaps > 4 calendar days      : %d (max %d days)\n', sum(gapDays > 4), max(gapDays));

% 2.2 Valuation date. The project sets "today" = 05-Nov-2025, but the last
% row is the previous trading day: the curve of t0 will therefore be built
% from the last available settlement prices (closing of the day before).
fprintf('Valuation date              : %s\n', char(prm.valuationDate, 'dd-MMM-yyyy'));
fprintf('Last available quotes       : %s (used as information at t0)\n', ...
    char(dates(end), 'dd-MMM-yyyy'));

% 2.3 Missing values. For each contract: % of missing days, longest run of
% consecutive missing days, and the quote on the last date (needed in Step 2
% to build the initial forward curve). Missing values come from illiquid
% days in which the exchange did not publish a settlement for that series.
isMiss  = isnan(P0);
pctMiss = 100 * mean(isMiss, 1);
maxRun  = maxConsecutiveTrue(isMiss);

% 2.4 Stale prices: a quote identical to the previous one. Occasional
% repetitions are normal, but long runs indicate a settlement that has not
% been updated (illiquidity). They produce zero returns that lower the
% volatility estimate; we report them (PctZero also appears in Sec. 8.2).
bothQuoted = ~isnan(P0(2:end, :)) & ~isnan(P0(1:end-1, :));
unchanged  = bothQuoted & (P0(2:end, :) == P0(1:end-1, :));
pctUnch    = 100 * sum(unchanged, 1) ./ max(sum(bothQuoted, 1), 1);
maxUnch    = maxConsecutiveTrue(unchanged);

availTab = table(pctMiss', maxRun', pctUnch', maxUnch', P0(end, :)', ...
    'RowNames', labels, 'VariableNames', ...
    {'PctMissing', 'LongestGapDays', 'PctUnchanged', 'LongestUnchangedRun', 'LastQuote'});
disp(availTab);
writetable(availTab, fullfile(tabDir, 'step1_availability.csv'), 'WriteRowNames', true);

lowLiq = pctMiss > 100 * (1 - prm.minAvail);
fprintf('Low-liquidity contracts (missing > %.0f%%): %s\n', ...
    100 * (1 - prm.minAvail), strjoin(labels(lowLiq), ', '));
fprintf(['  -> their statistics are less reliable (fewer returns). They are kept in\n' ...
         '     the Step 1 dataset, but in Step 2 they are NOT used to build the monthly\n' ...
         '     curve: their intermittent quotes would change the partition of the curve\n' ...
         '     from day to day. Their delivery periods remain priced by the quarterly\n' ...
         '     and yearly products that contain them.\n']);

% 2.5 Missing values by year: shows whether gaps are structural (a contract
% never quoted in some years) or sporadic (illiquid days spread over time).
yrs = unique(year(dates));
pctMissYear = zeros(numel(yrs), nC);
for i = 1:numel(yrs)
    pctMissYear(i, :) = 100 * mean(isMiss(year(dates) == yrs(i), :), 1);
end
fig = figure('Name', 'Missing values by year', 'Position', [100 100 1100 420]);
hm = heatmap(labels, string(yrs), round(pctMissYear));
hm.Title = 'Missing quotes by year (%)';
hm.Colormap = flipud(gray);
hm.FontSize = 8;
saveFigure(fig, figDir, 'step1_missing_by_year');

%% 3. NON-POSITIVE PRICES (A2) ---------------------------------------------
% Log-returns require strictly positive prices. Base-load monthly,
% quarterly and yearly swaps average the price over hundreds of hours, so a
% value <= 0 is not plausible for these products (negative prices occur for
% single hours, not for monthly/yearly averages): it is a data error and it
% is replaced by NaN (i.e. treated as a missing quote).
fprintf('\n---------- A2. Non-positive prices ----------\n');
nonPos = P0 <= 0;                  % NaN <= 0 is false, so only real values
[iRow, iCol] = find(nonPos);
for k = 1:numel(iRow)
    t = iRow(k); j = iCol(k);
    fprintf('%s  %s = %.2f   (previous day %.2f, next day %.2f) -> set to NaN\n', ...
        char(dates(t), 'yyyy-MM-dd'), labels{j}, P0(t, j), ...
        P0(max(t-1, 1), j), P0(min(t+1, nObs), j));
end
if isempty(iRow), fprintf('None found.\n'); end
P1 = P0;
P1(nonPos) = NaN;

%% 4. LOG-RETURNS AND ROLL JUMPS (A3) --------------------------------------
% Daily log-returns x_i = ln(P_{t_i}/P_{t_{i-1}}) (G&S Sec. 2), computed only
% between consecutive quoted days. On roll days (new month for M series,
% new quarter for Q series, new year for Y series) the column changes the
% underlying contract, so that "return" is removed (see computeLogReturns).
fprintf('\n---------- A3. Roll jumps ----------\n');
[R1, isRoll, R1all] = computeLogReturns(P1, dates, type);

% Empirical evidence of the roll effect: mean absolute return on roll days
% vs all other days. A ratio well above 1 confirms that roll-day returns
% are not genuine price changes but the price difference between two
% different delivery periods (seasonality of the curve).
absRoll = NaN(1, nC);
absNorm = NaN(1, nC);
for j = 1:nC
    x  = R1all(:, j);
    ok = ~isnan(x);
    absRoll(j) = mean(abs(x(ok &  isRoll(:, j))));
    absNorm(j) = mean(abs(x(ok & ~isRoll(:, j))));
end
rollTab = table(absRoll', absNorm', (absRoll ./ absNorm)', ...
    'RowNames', labels, 'VariableNames', ...
    {'MeanAbsRet_RollDays', 'MeanAbsRet_OtherDays', 'Ratio'});
disp(rollTab);
writetable(rollTab, fullfile(tabDir, 'step1_roll_effect.csv'), 'WriteRowNames', true);
fprintf('Median ratio roll / other days: %.1f -> roll-day returns removed (%d returns).\n', ...
    median(rollTab.Ratio, 'omitnan'), sum(isRoll(:) & ~isnan(R1all(:))));

% Figure: returns of DE Q1 with the roll days highlighted.
jQ = find(strcmp(labels, 'DE Q1'));
fig = figure('Name', 'Roll effect', 'Position', [100 100 1000 380]);
plot(dates, R1all(:, jQ), '-', 'Color', [0.6 0.6 0.6]); hold on;
rr = isRoll(:, jQ) & ~isnan(R1all(:, jQ));
plot(dates(rr), R1all(rr, jQ), 'r.', 'MarkerSize', 14);
grid on; ylabel('daily log-return');
title('DE Q1: raw log-returns, roll days (start of quarter) in red');
legend('all days', 'roll days', 'Location', 'best');
saveFigure(fig, figDir, 'step1_roll_effect');

%% 5. DATA ERRORS: GLITCH DAYS AND BAD TICKS (A4) --------------------------
% Data errors must be removed from the PRICES (not only from the returns),
% because the prices are the input of the monthly curve in Step 2.
fprintf('\n---------- A4. Data errors ----------\n');

% 5.1 Whole-row glitches: dates in which (almost) all contracts jump and
% fully revert the next day (see detectGlitchDays for the criterion).
Z1 = robustZScore(R1, prm.zWindow, prm.zMinObs);
[isGlitch, gInfo] = detectGlitchDays(R1, Z1, prm);
for t = find(isGlitch)'
    fprintf('Glitch day %s: %.0f%% of contracts with |z|>%d, %.0f%% reverting -> row set to NaN\n', ...
        char(dates(t), 'yyyy-MM-dd'), 100 * gInfo.fracBig(t), prm.k, 100 * gInfo.fracRev(t));
end
if ~any(isGlitch), fprintf('No glitch day found.\n'); end
P2 = P1;
P2(isGlitch, :) = NaN;

% 5.2 Isolated bad ticks: one contract jumps and reverts while the rest of
% its market is calm (see detectBadTicks). Computed AFTER removing the
% glitch rows, otherwise the glitch would contaminate the z-scores.
R2 = computeLogReturns(P2, dates, type);
Z2 = robustZScore(R2, prm.zWindow, prm.zMinObs);
badTick = detectBadTicks(R2, Z2, country, prm);
[iRow, iCol] = find(badTick);
[~, ord] = sort(dates(iRow));                    % chronological listing
for k = ord'
    t = iRow(k); j = iCol(k);
    fprintf('Bad tick %s  %-6s = %8.2f  (previous %8.2f, next %8.2f) -> NaN\n', ...
        char(dates(t), 'yyyy-MM-dd'), labels{j}, P2(t, j), P2(t-1, j), P2(t+1, j));
end
fprintf('Total bad ticks removed: %d\n', numel(iRow));
P3 = P2;
P3(badTick) = NaN;          % FINAL CLEAN PRICES

%% 6. OUTLIERS IN THE RETURNS (A5) -----------------------------------------
% After removing errors, some returns are still extremely large: these are
% genuine market jumps (e.g. 24-Feb-2022). The Gaussian HJM model cannot
% generate jumps, so G&S (Sec. 5) filter outliers before the PCA, quoting
% the iterative 3-sigma method of Cartea & Figueroa (2005). We compare it
% with a local robust filter (|z| > 5 w.r.t. a moving median/MAD).
fprintf('\n---------- A5. Outliers in the returns ----------\n');
[R3, isRoll] = computeLogReturns(P3, dates, type);   % returns of the clean prices
Z3 = robustZScore(R3, prm.zWindow, prm.zMinObs);
isOutLocal  = abs(Z3) > prm.k;                       % NaN -> false
isOutCartea = filterOutliersCartea(R3, prm.kCartea);

% Share of returns removed per year by each method.
pctOutLocal  = zeros(numel(yrs), 1);
pctOutCartea = zeros(numel(yrs), 1);
for i = 1:numel(yrs)
    rows   = year(dates) == yrs(i);
    nValid = sum(~isnan(R3(rows, :)), 'all');
    pctOutLocal(i)  = 100 * sum(isOutLocal(rows, :),  'all') / nValid;
    pctOutCartea(i) = 100 * sum(isOutCartea(rows, :), 'all') / nValid;
end
outTab = table(yrs, pctOutLocal, pctOutCartea, 'VariableNames', ...
    {'Year', 'PctRemoved_LocalRobust', 'PctRemoved_Cartea3sigma'});
disp(outTab);
writetable(outTab, fullfile(tabDir, 'step1_outliers_by_year.csv'));

fig = figure('Name', 'Outlier filters', 'Position', [100 100 900 380]);
bar(yrs, [pctOutLocal pctOutCartea]); grid on;
ylabel('% of returns removed');
legend(sprintf('local robust |z| > %d', prm.k), ...
       sprintf('global iterative %d\\sigma (Cartea-Figueroa)', prm.kCartea), 'Location', 'northwest');
title('Share of returns flagged as outliers, by year');
saveFigure(fig, figDir, 'step1_outlier_filters');

% CHOICE. The global filter measures every return against ONE standard
% deviation estimated on 10 years, dominated by the calm 2015-2020 period:
% it removes a large fraction of the 2021-2023 returns, i.e. it deletes the
% crisis regime and would make us underestimate volatility. The local
% filter compares each return with the volatility of its own period and
% removes only a small number of truly extreme days. We adopt the local one.
fprintf('Adopted: local robust filter. Removed %d returns (%.2f%% of the valid ones).\n', ...
    sum(isOutLocal(:)), 100 * sum(isOutLocal(:)) / sum(~isnan(R3(:))));

% The largest removed returns: they should be recognisable market events.
[~, ordZ] = sort(abs(Z3(isOutLocal)), 'descend');
[iRow, iCol] = find(isOutLocal);
fprintf('Ten most extreme returns removed:\n');
for k = ordZ(1:min(10, numel(ordZ)))'
    t = iRow(k); j = iCol(k);
    fprintf('   %s  %-6s  return %+7.2f%%   robust z %+6.1f\n', ...
        char(dates(t), 'yyyy-MM-dd'), labels{j}, 100 * R3(t, j), Z3(t, j));
end

Rraw   = R3;                 % roll-free, error-free returns, NO outlier filter
Rclean = R3;
Rclean(isOutLocal) = NaN;    % returns used in the analysis (and later in the PCA)

%% 7. MISSING VALUES POLICY AND SAVING (A6) --------------------------------
% POLICY: no imputation. Prices are left NaN where not quoted and returns
% are computed only between consecutive quoted days. Reasons:
%   * forward-filling creates fake zero returns followed by catch-up jumps:
%     the volatility is preserved on average, but the daily distribution
%     (kurtosis, share of zero returns, autocorrelation), which is what we
%     test here, is distorted;
%   * interpolating over time invents prices in a market with jumps;
%   * in Step 2 the monthly forward curve is rebuilt every day from the
%     liquid products: the reconstructed fixed-delivery products F_Mh(t,T)
%     are the dataset on which G&S run the PCA (Sec. 4.1). Only there, and
%     only to build the curve, short gaps could be bridged with the last
%     quote (fillShortGaps.m, Step 2 prm.maxFillGap). The default is no
%     filling for the returns; the curve of t0 uses the quotes of the last
%     few days (levels only, Step 2 prm.t0FillGap).
% Statistics in this step are computed on all available returns of each
% series (pairwise for correlations).
fprintf('\n---------- A6. Final dataset ----------\n');
nRetClean = sum(~isnan(Rclean), 1);
fprintf('Valid clean returns per contract: min %d (%s), max %d (%s)\n', ...
    min(nRetClean), labels{find(nRetClean == min(nRetClean), 1)}, ...
    max(nRetClean), labels{find(nRetClean == max(nRetClean), 1)});

step1.dates       = dates;
step1.labels      = labels;
step1.names       = data.names;
step1.country     = country;
step1.type        = type;
step1.h           = data.h;
step1.Praw        = P0;          % original prices
step1.P           = P3;          % CLEAN prices (input of Step 2)
step1.Rraw        = Rraw;        % returns without outlier filter
step1.Rclean      = Rclean;      % returns with outlier filter
step1.isRoll      = isRoll;
step1.isOutlier   = isOutLocal;
step1.isGlitchDay = isGlitch;
step1.badTick     = badTick;
step1.nonPositive = nonPos;
step1.prm         = prm;
save(fullfile(resDir, 'step1_cleanData.mat'), 'step1');
fprintf('Saved results/step1_cleanData.mat\n');

%% 8. STATISTICAL ANALYSIS (B) ---------------------------------------------
fprintf('\n==================== STEP 1: STATISTICS ====================\n');
iFocus = zeros(1, numel(prm.focusLabels));
for k = 1:numel(prm.focusLabels)
    iFocus(k) = find(strcmp(labels, prm.focusLabels{k}));
end
iDE = find(strcmp(country, 'DE'));
iFR = find(strcmp(country, 'FR'));
tenors = erase(labels(iDE), 'DE ');      % 'M1' ... 'Y3' (same order for FR)
regStart = [prm.regimes.start];
regStop  = [prm.regimes.stop];

%% 8.1 Price history --------------------------------------------------------
% Log scale because prices range from ~20 to ~1000 EUR/MWh: equal vertical
% distances = equal percentage changes. The vertical lines mark the regimes.
fig = figure('Name', 'Prices', 'Position', [100 100 1100 750]);
pairsP = {'DE M1', 'FR M1'; 'DE Q1', 'FR Q1'; 'DE Y1', 'FR Y1'};
for p = 1:3
    subplot(3, 1, p);
    semilogy(dates, P3(:, strcmp(labels, pairsP{p, 1})), 'b'); hold on;
    semilogy(dates, P3(:, strcmp(labels, pairsP{p, 2})), 'r');
    for r = 2:nReg, xline(regStart(r), 'k--', 'HandleVisibility', 'off'); end
    grid on; ylabel('EUR/MWh');
    legend(pairsP{p, :}, 'Location', 'northwest');
    title(sprintf('Clean prices: %s vs %s', pairsP{p, :}));
end
saveFigure(fig, figDir, 'step1_prices');

%% 8.2 Descriptive statistics of the log-returns ----------------------------
% Full-sample statistics of the clean returns, and comparison of
% volatility / kurtosis with and without the outlier filter (to show that
% the filter removes tail events but does not change the volatility level).
statClean = descriptiveStats(Rclean, labels, dt);
statRaw   = descriptiveStats(Rraw,   labels, dt);
fprintf('\nDescriptive statistics of clean daily log-returns (full sample):\n');
disp(statClean);
writetable(statClean, fullfile(tabDir, 'step1_descriptive_clean.csv'), 'WriteRowNames', true);
writetable(statRaw,   fullfile(tabDir, 'step1_descriptive_raw.csv'),   'WriteRowNames', true);

filtTab = table(statRaw.AnnVol, statClean.AnnVol, statRaw.ExKurt, statClean.ExKurt, ...
    'RowNames', labels, 'VariableNames', ...
    {'AnnVol_noFilter', 'AnnVol_filtered', 'ExKurt_noFilter', 'ExKurt_filtered'});
fprintf('Effect of the outlier filter:\n');
disp(filtTab);

%% 8.3 Statistics by regime --------------------------------------------------
% If volatility were constant (model assumption), the annualised volatility
% would be similar in the three sub-periods. We also look at kurtosis: part
% of the full-sample fat tails is due to MIXING regimes with different
% volatility (a mixture of normals with different variances is leptokurtic).
volReg  = NaN(nC, nReg);
kurtReg = NaN(nC, nReg);
for r = 1:nReg
    rows = dates >= regStart(r) & dates <= regStop(r);
    sr   = descriptiveStats(Rclean(rows, :), labels, dt);
    volReg(:, r)  = sr.AnnVol;
    kurtReg(:, r) = sr.ExKurt;
end
regTab = array2table([volReg kurtReg], 'RowNames', labels, 'VariableNames', ...
    [strcat('AnnVol_', {prm.regimes.name}), strcat('ExKurt_', {prm.regimes.name})]);
fprintf('Annualised volatility and excess kurtosis by regime:\n');
disp(regTab);
writetable(regTab, fullfile(tabDir, 'step1_regimes.csv'), 'WriteRowNames', true);

%% 8.4 Samuelson effect -------------------------------------------------------
% G&S (Sec. 3.2) use a volatility decreasing with time to delivery
% (Samuelson, 1965): news affect the near delivery periods more. Within each
% delivery type (M, Q, Y) volatility should decrease with the index h.
% Note: Q and Y are also less volatile because they average the price over
% longer delivery periods (averaging effect).
volFull = [statClean.AnnVol(iDE) statClean.AnnVol(iFR)];
volPost = [volReg(iDE, nReg) volReg(iFR, nReg)];
fig = figure('Name', 'Samuelson effect', 'Position', [100 100 1100 420]);
subplot(1, 2, 1);
bar(categorical(tenors, tenors), 100 * volFull); grid on;
ylabel('annualised volatility (%)'); legend('DE', 'FR');
title('Volatility term structure - full sample');
subplot(1, 2, 2);
bar(categorical(tenors, tenors), 100 * volPost); grid on;
ylabel('annualised volatility (%)'); legend('DE', 'FR');
title(sprintf('Volatility term structure - %s', prm.regimes(nReg).name));
saveFigure(fig, figDir, 'step1_samuelson');

% Two checks per delivery type: (i) strictly decreasing in h (strict, it
% can fail because of noise or illiquidity of the back contracts); (ii)
% front contract more volatile than the last one (the robust statement of
% the Samuelson effect). Caveat: a rolling series like Qc4 does not always
% refer to the same season (winter quarters are more volatile than summer
% ones), so the cleanest test of the effect is on the monthly fixed-delivery
% forwards of Step 2.
typeDE = type(iDE);
for tp = 'MQY'
    v = volFull(typeDE == tp, :);
    fprintf(['Samuelson check, %s contracts: strictly decreasing DE %d | FR %d;' ...
             '  front > back DE %d (%.0f%% vs %.0f%%) | FR %d (%.0f%% vs %.0f%%)\n'], ...
        tp, all(diff(v(:, 1)) <= 0), all(diff(v(:, 2)) <= 0), ...
        v(1, 1) > v(end, 1), 100 * v(1, 1), 100 * v(end, 1), ...
        v(1, 2) > v(end, 2), 100 * v(1, 2), 100 * v(end, 2));
end

%% 8.5 Correlation of log-returns (B1) -------------------------------------
% High correlation between contracts is the empirical reason why a few
% factors can drive the whole multi-commodity curve (G&S Sec. 2, Fig. 2).
% Correlations are computed pairwise (all days in which both are quoted).
C = corrcoef(Rclean, 'Rows', 'pairwise');
fig = figure('Name', 'Correlation', 'Position', [100 100 900 780]);
hm = heatmap(labels, labels, round(C, 2));
hm.Title = 'Correlation of clean daily log-returns';
hm.ColorLimits = [min(0, min(C(:))) 1];
hm.FontSize = 7;
saveFigure(fig, figDir, 'step1_correlation');
writetable(array2table(C, 'RowNames', labels, ...
    'VariableNames', matlab.lang.makeValidName(labels)), ...
    fullfile(tabDir, 'step1_correlation.csv'), 'WriteRowNames', true);

% Cross-country correlation for the same tenor (DE vs FR): coupling of the
% two markets (interconnected grids, common gas price as marginal fuel).
crossCorr = zeros(numel(iDE), 1);
for k = 1:numel(iDE)
    crossCorr(k) = C(iDE(k), iFR(k));
end
crossTab = table(crossCorr, 'RowNames', tenors, 'VariableNames', {'Corr_DE_FR'});
disp(crossTab);

% Rolling correlations: the dependence structure is also not constant.
pairsC = {'DE Y1', 'FR Y1'; 'DE M1', 'FR M1'; 'DE M1', 'DE Y1'};
rc = NaN(nObs, size(pairsC, 1));
for p = 1:size(pairsC, 1)
    rc(:, p) = rollingCorrelation(Rclean(:, strcmp(labels, pairsC{p, 1})), ...
        Rclean(:, strcmp(labels, pairsC{p, 2})), prm.corrWindow, prm.corrMinObs);
end
fig = figure('Name', 'Rolling correlation', 'Position', [100 100 1000 380]);
plot(dates, rc); grid on; ylim([0 1]);
for r = 2:nReg, xline(regStart(r), 'k--', 'HandleVisibility', 'off'); end
legend(strcat(pairsC(:, 1), {' vs '}, pairsC(:, 2)), 'Location', 'southwest');
title(sprintf('Rolling %d-day correlation of log-returns', prm.corrWindow));
saveFigure(fig, figDir, 'step1_rolling_correlation');

% Preview of the dimension reduction: eigenvalues of the correlation matrix
% of the most liquid contracts, on the days in which all of them are
% quoted. This is only indicative: the actual PCA (Step 3) is done on the
% reconstructed monthly forwards.
nRet   = sum(~isnan(Rclean), 1);
liquid = nRet >= prm.liquidFrac * max(nRet);
rowsFull = all(~isnan(Rclean(:, liquid)), 2);
ev    = sort(eig(corrcoef(Rclean(rowsFull, liquid))), 'descend');
share = cumsum(ev) / sum(ev);
fprintf('Eigenvalue preview on %d liquid contracts (%d common days):\n', sum(liquid), sum(rowsFull));
fprintf('   variance explained by 1, 2, 3 factors: %.1f%%, %.1f%%, %.1f%%\n', 100 * share(1:3));

%% 8.6 Autocorrelation (B2) ------------------------------------------------
% G&S (Sec. 2, Fig. 3) compute the ACF of log-returns up to lag 20 to check
% the independence of the increments, required to model the prices with
% Levy (here Brownian) drivers. For each contract we report ACF(1) and the
% Ljung-Box test at 10 and 20 lags. We also report ACF(1) BEFORE the
% cleaning of data errors: bad ticks create spurious negative ACF(1).
[acfAll, band, LBQ, LBp] = acfLjungBox(Rclean, prm.maxLag, prm.lbLags);
acf1   = acfAll(1, :)';
acf1Bf = acfLjungBox(R1, 1, [])';          % roll-free but before error cleaning
acfTab = table(acf1Bf, acf1, band, LBQ(:, 1), LBp(:, 1), LBQ(:, 2), LBp(:, 2), ...
    'RowNames', labels, 'VariableNames', ...
    {'ACF1_beforeCleaning', 'ACF1', 'Band95', 'LB_Q10', 'LB_p10', 'LB_Q20', 'LB_p20'});
fprintf('\nAutocorrelation of clean log-returns:\n');
disp(acfTab);
writetable(acfTab, fullfile(tabDir, 'step1_acf_ljungbox.csv'), 'WriteRowNames', true);

% Figure in the style of G&S Fig. 3.
fig = plotACFGrid(acfAll, band, iFocus, labels, 'ACF log-returns', 'ACF');
saveFigure(fig, figDir, 'step1_acf');

%% 8.7 Distribution (B3) ---------------------------------------------------
% G&S (Sec. 2, Fig. 4) compare the empirical density of log-returns with
% the fitted normal: real returns are more peaked, fat-tailed and skewed.
% We show (i) histogram vs normal, (ii) the same on log scale, where tails
% are visible, (iii) QQ-plots vs the normal; Jarque-Bera is in statClean.
[fig1, fig2, fig3] = plotReturnDistributions(Rclean, iFocus, labels, statClean, 'Step 1');
saveFigure(fig1, figDir, 'step1_densities');
saveFigure(fig2, figDir, 'step1_logdensities');
saveFigure(fig3, figDir, 'step1_qqplots');

%% 8.8 Time-varying volatility (B4) -----------------------------------------
% (i) rolling volatility: shows regimes and clustering;
% (ii) ACF of SQUARED returns + McLeod-Li test (Ljung-Box on squared
%      returns): returns may be uncorrelated but not independent, if large
%      moves tend to be followed by large moves (ARCH effect).
volRoll = rollingVolatility(Rclean, prm.volWindow, prm.volMinFrac, dt);
fig = figure('Name', 'Rolling volatility', 'Position', [100 100 1100 600]);
pairsV = {'DE M1', 'FR M1'; 'DE Y1', 'FR Y1'};
for p = 1:2
    subplot(2, 1, p);
    plot(dates, 100 * volRoll(:, strcmp(labels, pairsV{p, 1})), 'b'); hold on;
    plot(dates, 100 * volRoll(:, strcmp(labels, pairsV{p, 2})), 'r');
    for r = 2:nReg, xline(regStart(r), 'k--', 'HandleVisibility', 'off'); end
    grid on; ylabel('annualised vol (%)');
    legend(pairsV{p, :}, 'Location', 'northwest');
    title(sprintf('%d-day rolling volatility', prm.volWindow));
end
saveFigure(fig, figDir, 'step1_rolling_volatility');
% Data of Fig. 1 of the report: clean Y1 prices and their rolling volatility.
iY1 = [find(strcmp(labels, 'DE Y1')), find(strcmp(labels, 'FR Y1'))];
y1Tab = table(cellstr(char(dates, 'yyyy-MM-dd')), P3(:, iY1(1)), P3(:, iY1(2)), ...
    100 * volRoll(:, iY1(1)), 100 * volRoll(:, iY1(2)), 'VariableNames', ...
    {'Date', 'DE_Y1', 'FR_Y1', 'VolPct_DE_Y1', 'VolPct_FR_Y1'});
writetable(y1Tab, fullfile(tabDir, 'step1_y1_prices_vol.csv'));

[acfSq, ~, mlQ, mlp] = acfLjungBox(Rclean.^2, prm.maxLag, prm.lbLags(end));   % squared returns
mlTab = table(acfSq(1, :)', acfSq(5, :)', mlQ, mlp, 'RowNames', labels, ...
    'VariableNames', {'ACFsq_lag1', 'ACFsq_lag5', 'McLeodLi_Q20', 'McLeodLi_p20'});
fprintf('\nVolatility clustering (squared returns):\n');
disp(mlTab);
writetable(mlTab, fullfile(tabDir, 'step1_mcleodli.csv'), 'WriteRowNames', true);

fig = plotACFGrid(acfSq, band, iFocus, labels, 'ACF squared returns', 'ACF squared');
saveFigure(fig, figDir, 'step1_acf_squared');

%% 8.9 Synchronous quotes and microstructure noise (B5) -----------------------
% The covariance of DAILY returns estimates dt*sigma*sigma' (G&S Sec. 3.5)
% only if all contracts are quoted at the same time and without noise.
%  (i) variance ratio VR(q) = Var(q-day return) / (q Var(daily return)):
%      about 1 under independent increments, < 1 with mean-reverting noise
%      (noisy settlements corrected the next days), > 1 with positive
%      autocorrelation;
% (ii) DE vs FR, same tenor: correlation of daily and of q-day returns, and
%      lead-lag correlations corr(DE_t, FR_t+1), corr(FR_t, DE_t+1). If the
%      two markets settle at different times, part of the common move of
%      day t appears in the other market only on day t+1: the daily
%      correlation is biased down, a lead-lag correlation is positive and
%      the q-day correlation recovers the common move.
% Computed on the whole sample and on the post-crisis regime (calibration
% window of Step 3). This is the evidence behind the q-day covariance of
% Step 3.
syncSamples = {true(nObs, 1), dates >= regStart(nReg) & dates <= regStop(nReg)};
syncNames   = {'Full', prm.regimes(nReg).name};
vrVals   = NaN(nC, 2);
syncVals = NaN(numel(iDE), 8);
for s = 1:2
    Rs = Rclean(syncSamples{s}, :);
    for j = 1:nC
        vrVals(j, s) = varianceRatio(Rs(:, j), prm.qSync);
    end
    for k = 1:numel(iDE)
        st = crossMarketStats(Rs(:, iDE(k)), Rs(:, iFR(k)), prm.qSync);
        syncVals(k, 4 * (s - 1) + (1:4)) = [st.corr1, st.corrQ, st.leadAB, st.leadBA];
    end
end
vrTab = array2table(vrVals, 'RowNames', labels, ...
    'VariableNames', strcat(sprintf('VR%d_', prm.qSync), syncNames));
syncTab = array2table(syncVals, 'RowNames', tenors, 'VariableNames', ...
    [strcat({'Corr1d_', sprintf('Corr%dd_', prm.qSync), 'DEtoFRnext_', 'FRtoDEnext_'}, syncNames{1}), ...
     strcat({'Corr1d_', sprintf('Corr%dd_', prm.qSync), 'DEtoFRnext_', 'FRtoDEnext_'}, syncNames{2})]);
fprintf('\nVariance ratio VR(%d) of the clean returns:\n', prm.qSync);
disp(vrTab);
fprintf('DE-FR synchronicity (same tenor): daily and %d-day correlation, lead-lag correlations:\n', prm.qSync);
disp(syncTab);
writetable(vrTab,   fullfile(tabDir, 'step1_variance_ratio.csv'), 'WriteRowNames', true);
writetable(syncTab, fullfile(tabDir, 'step1_nonsync_DE_FR.csv'),  'WriteRowNames', true);

%% 9. SUMMARY: WHICH PROPERTIES HOLD AND WHAT THEY IMPLY FOR THE MODEL ------
fprintf('\n==================== STEP 1: SUMMARY ====================\n');

% B1 - correlation
fprintf('[B1] Correlation: median DE-FR same-tenor correlation %.2f; first factor\n', median(crossCorr));
fprintf('     explains %.0f%% of the variance of the liquid contracts, three factors %.0f%%.\n', ...
    100 * share(1), 100 * share(3));
fprintf('     -> strong co-movement: a low-dimensional factor model (PCA) is justified.\n');

% B2 - autocorrelation. We separate lag 1 from the higher lags, because the
% two have different interpretations.
maxAbsHigh = max(abs(acfAll(2:end, :)), [], 1);      % largest |ACF(k)|, k = 2..20
fprintf('[B2] Autocorrelation: median ACF(1) = %+.3f (95%% band ~ %.3f);\n', ...
    median(acf1), median(band));
fprintf('     median over contracts of max |ACF(k)|, k = 2..%d: %.3f;\n', prm.maxLag, median(maxAbsHigh));
fprintf('     Ljung-Box(20) rejects at 5%% for %d of %d contracts.\n', sum(LBp(:, 2) < 0.05), nC);
fprintf(['     -> beyond lag 1 the autocorrelations are small: no exploitable linear\n' ...
         '        dependence. A positive ACF(1) is typical of exchange SETTLEMENT prices\n' ...
         '        of illiquid products (prices partly carried over / smoothed from the\n' ...
         '        previous day, non-synchronous updates across contracts). With ~2500\n' ...
         '        observations it is statistically significant. Practical consequence:\n' ...
         '        with ACF(1) = rho the variance of multi-day returns is about (1+2rho)\n' ...
         '        times the one implied by daily returns, so daily volatility slightly\n' ...
         '        UNDERESTIMATES longer-horizon volatility. The independent-increments\n' ...
         '        assumption of G&S is kept as an approximation; this is discussed\n' ...
         '        again when calibrating in Step 3.\n']);

% B3 - distribution
fprintf('[B3] Distribution: Jarque-Bera rejects normality for %d of %d contracts;\n', sum(statClean.pJB < 0.01), nC);
fprintf('     excess kurtosis from %.1f to %.1f, skewness from %.2f to %.2f;\n', ...
    min(statClean.ExKurt), max(statClean.ExKurt), min(statClean.Skew), max(statClean.Skew));
fprintf('     returns beyond 3 std: median %.2f%% (normal: 0.27%%).\n', median(statClean.PctOut3Sd));
fprintf(['     -> fat tails and asymmetry, as in G&S Fig. 4. The Gaussian HJM is kept as a\n' ...
         '        practitioner approximation (simple, stable multi-factor calibration).\n']);

% B4 - volatility
jY = find(strcmp(labels, 'DE Y1'));
fprintf('[B4] Volatility: DE Y1 annualised vol %.0f%% / %.0f%% / %.0f%% (pre / crisis / post);\n', ...
    100 * volReg(jY, 1), 100 * volReg(jY, 2), 100 * volReg(jY, 3));
fprintf('     McLeod-Li rejects for %d of %d contracts (volatility clustering).\n', sum(mlp < 0.05), nC);
fprintf(['     -> the constant-volatility assumption does not hold over 10 years: the\n' ...
         '        calibration window of Step 3 must be chosen to represent the current\n' ...
         '        regime. Volatility broadly decreases with time to delivery\n' ...
         '        (front > back contract for every delivery type, Samuelson effect);\n' ...
         '        the exceptions to strict monotonicity involve illiquid back\n' ...
         '        contracts (e.g. FR Q4, FR Y3) and are re-checked on the monthly\n' ...
         '        fixed-delivery forwards in Step 2.\n']);
% B5 - synchronous quotes
fprintf(['[B5] Synchronicity (%s regime): DE-FR correlation daily vs %d-day, median over tenors\n' ...
         '     %.2f vs %.2f; median lead-lag corr(DE_t, FR_t+1) %.2f, corr(FR_t, DE_t+1) %.2f;\n' ...
         '     median VR(%d) %.2f.\n'], prm.regimes(nReg).name, prm.qSync, median(syncVals(:, 5)), ...
    median(syncVals(:, 6)), median(syncVals(:, 7)), median(syncVals(:, 8)), prm.qSync, ...
    median(vrVals(:, 2), 'omitnan'));
fprintf(['     -> quotes of the two markets are not synchronous: the daily covariance\n' ...
         '        underestimates the DE-FR covariance. Step 3 estimates it on q-day\n' ...
         '        returns.\n']);
fprintf('\nStep 1 completed. Figures in results/figures, tables in results/tables.\n');
