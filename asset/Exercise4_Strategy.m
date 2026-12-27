%% =========================================================================
%  EXERCISE 4 - INVESTMENT STRATEGY: BL MOMENTUM VIEWS ON AN ERC PRIOR
%  Computational Finance 2026-2027 - Asset management exam, Group 03, Version A
%
%  QUESTIONS (exam text)
%    4a  Design one strategy on the 10 assets (Strategy_ID = E4_STRATEGY):
%        intuition, information set, construction rule, parameters,
%        constraints, rebalancing. Fully invested, long-only,
%        0 <= w_i <= 35% at every decision date, at most monthly rebalancing.
%    4b  Backtest on 04 Jan 2010 - 29 Dec 2023, no look-ahead (weights use
%        information up to the Formation_Date and are held from the next
%        trading day); gross and net performance, costs 10 bps x turnover,
%        initial entry free; compare at least with Equal Weight.
%    4c  Common metrics on the full period; robustness, drawdowns, turnover,
%        concentration and drivers of performance.
%    4d  After the main submission, apply the same rules unchanged to the
%        hidden period (Exam_Asset_Prices_HiddenOOS.xlsx, 02 Jan 2024 -
%        30 Oct 2026) and append the new weight rows.
%  ANSWER - THE RULE (Sec. 4 of the report)
%    Monthly, on the last 12 calendar months of daily returns:
%    prior = ERC with 0 <= w_i <= 35% and Equity >= 25%; equilibrium returns
%    by reverse optimisation (MRP 5%); one absolute view per asset from the
%    risk-adjusted, relative 12-1 momentum, Q = pi + kappa sigma S with
%    kappa = 0.10, c = 1, tau = 1/252; Maximum Sharpe on the BL posterior
%    with the risk share of each asset class within +-30% (relative) of the
%    prior's. Net 2010-2023: CAGR 6.12%, vol 5.67%, Sharpe 1.08, MDD -16.4%.
%
%  4d: set prm.runHiddenOOS = true once the hidden file is released (put it
%  next to Exam_Asset_Prices.xlsx). Methodology, parameters and constraints
%  are NOT changed: the hidden prices are appended to the in-sample ones, the
%  same monthly rule is run on the whole history (the 2010-2023 weights are
%  unchanged) and performance is also reported on the hidden period alone.
%
%  INPUT : data/Exam_Asset_Prices.xlsx, data/Exam_Asset_Mapping.xlsx,
%          results/Group03_Weights.xlsx (written by Exercise3_RiskBased.m)
%  OUTPUT: results/ex4_strategy.mat, results/figures/ex4_*.png,
%          results/tables/ex4_*.csv, DYNAMIC_WEIGHTS and INFO of the workbook
%  =========================================================================

%% 0. SETUP ----------------------------------------------------------------
clearvars; close all; clc;

rootDir = fileparts(mfilename('fullpath'));
if isempty(rootDir)
    rootDir = pwd;
end
addpath(fullfile(rootDir, 'functions'));
[resDir, figDir, tabDir] = projectFolders(rootDir);
dataDir = findDataFolder(rootDir);

% ---------------- Parameters ---------------------------------------------
% All rules and parameters are frozen at the main submission (exam, 4b).
prm.runHiddenOOS   = false;                    % 4d switch (see the header)
prm.hiddenFile     = 'Exam_Asset_Prices_HiddenOOS.xlsx';
prm.oosStart       = datetime(2024, 1, 1);
prm.periodsPerYear = 252;
prm.rfAnnual       = 0;
prm.lookbackMonths = 12;      % covariance, volatility and momentum use the last 12 calendar months
prm.maxWeight      = 0.35;    % 0 <= w_i <= 35% (exam)
prm.minEquity      = 0.25;    % equity floor: one quarter of capital for one of four classes, set a priori
prm.kappa          = 0.10;    % view intensity, read as the information coefficient of a weak signal
prm.theta          = 0.30;    % relative width of the group risk bands
prm.marketRiskPremium = 0.05; % scale of the equilibrium returns, as in Exercise 2
prm.c              = 1;       % view confidence: Omega = c tau diag(Sigma)
prm.tau            = 1/252;   % one year of daily data, as in the 1/T rule of Exercise 2
prm.signalCap      = 2;       % winsorisation of the momentum score
prm.costRate       = 0.0010;  % 10 bps x turnover (exam)
prm.kappaGrid      = [0.05; 0.10; 0.20];          % sensitivity (4c)
prm.thetaGrid      = [0.15; 0.25; 0.30; 0.50];    % sensitivity (4c)
prm.groupLabels    = {'Equity', 'Government Bonds', 'Credit', 'Real Assets'};
prm.ids = struct('groupID', "Group03", 'version', "A", 'strategyID', "E4_STRATEGY", ...
                 'strategyType', 'Dynamic', 'frequency', 'Monthly');
options = optimoptions('fmincon', 'Display', 'off', 'Algorithm', 'sqp', ...
    'ConstraintTolerance', 1e-10, 'OptimalityTolerance', 1e-10, ...
    'StepTolerance', 1e-12, 'MaxIterations', 2000, 'MaxFunctionEvaluations', 1e5);

fprintf('==================== EXERCISE 4: STRATEGY ====================\n');

%% 1. DATA ------------------------------------------------------------------
[dates, prices, assetNames] = loadPrices(fullfile(dataDir, 'Exam_Asset_Prices.xlsx'), 'Sheet1');
if prm.runHiddenOOS
    [dates, prices] = appendHiddenPrices(dates, prices, assetNames, fullfile(dataDir, prm.hiddenFile));
end
[ret, retDates] = simpleReturns(prices, dates);
[T, N] = size(ret);
G = groupMatrix(fullfile(dataDir, 'Exam_Asset_Mapping.xlsx'), assetNames, prm.groupLabels);
G_equity = G(1,:);

%% 2. REBALANCING DATES -----------------------------------------------------
% Formation date = last trading day of each month; effective = next trading day.
[formationDates, effectiveIdx, nInit] = monthlyRebalanceDates(dates, retDates, prm.lookbackMonths);
effectiveDates = retDates(effectiveIdx);
nDates = numel(formationDates);
fprintf('First formation date: %s -> effective %s\n', char(formationDates(1), 'dd-MMM-yyyy'), ...
    char(effectiveDates(1), 'dd-MMM-yyyy'));
fprintf('Last formation date:  %s -> effective %s\n', char(formationDates(end), 'dd-MMM-yyyy'), ...
    char(effectiveDates(end), 'dd-MMM-yyyy'));
fprintf('Number of rebalances: %d\n', nDates);

%% 3. MONTHLY LOOP - RISK MODEL, ERC PRIOR, MOMENTUM SIGNAL -----------------
% These inputs do not depend on kappa and theta: computed once and stored.
lb = zeros(N,1);
ub = prm.maxWeight * ones(N,1);
W_prior   = nan(nDates, N);
Signal    = nan(nDates, N);
Signal6   = nan(nDates, N);                    % 6-1 momentum (sensitivity only)
Mom12     = nan(nDates, N);                    % raw 12-1 return (diagnostics only)
SignalRaw = nan(nDates, N);                    % score before winsorising (diagnostics only)
W_prior(1:nInit,:) = 1/N;                      % initial dates: Equal Weight
SigmaStore = cell(nDates, 1);
piStore    = cell(nDates, 1);
W_IV  = W_prior;                               % comparison rule: inverse volatility
W_MSR = W_prior;                               % comparison rule: historical Max Sharpe

for k = nInit+1:nDates
    d = formationDates(k);

    % risk model: daily returns of the last 12 calendar months up to the formation date
    monthStart  = dateshift(d, 'start', 'month');
    windowStart = monthStart - calmonths(prm.lookbackMonths-1);
    retWindow = ret(retDates >= windowStart & retDates <= d, :);
    Sigma = cov(retWindow) * prm.periodsPerYear;
    Sigma = (Sigma + Sigma')/2;
    assetVol = sqrt(diag(Sigma));

    % prior: ERC under the mandate (non-convex -> multi-start, keep the best)
    starts = [ones(N,1)/N, (1./assetVol)/sum(1./assetVol), W_prior(k-1,:)'];
    w0 = ercWeights(Sigma, starts, -G_equity, -prm.minEquity, lb, ub, options);
    if isempty(w0)
        warning('Exercise4:priorNoConvergence', 'ERC prior: no start converged on %s, previous prior kept.', ...
            char(d, 'dd-MMM-yyyy'));
        w0 = W_prior(k-1,:)';                  % feasible: satisfies the cap and the equity floor
    end
    W_prior(k,:) = w0';
    piEq = impliedReturns(Sigma, w0, prm.marketRiskPremium);

    % momentum 12-1 and 6-1: price 1 month ago over price 12 (6) months ago
    iStart = find(dates < windowStart, 1, 'last');  if isempty(iStart), iStart = 1; end
    iSkip  = find(dates < monthStart, 1, 'last');
    i6     = find(dates < monthStart - calmonths(5), 1, 'last');  if isempty(i6), i6 = 1; end
    [S, raw, mom] = momentumSignal(prices(iSkip,:), prices(iStart,:), assetVol, prm.signalCap);
    Signal(k,:) = S';  SignalRaw(k,:) = raw';  Mom12(k,:) = mom;
    Signal6(k,:) = momentumSignal(prices(iSkip,:), prices(i6,:), assetVol, prm.signalCap)';

    SigmaStore{k} = Sigma;
    piStore{k}    = piEq;

    % inverse volatility (below the 35% cap in all months)
    W_IV(k,:) = ((1./assetVol) / sum(1./assetVol))';
    % Max Sharpe with the historical mean of the same window, long-only, cap 35%
    muHist = mean(retWindow, 1)' * prm.periodsPerYear;
    [wMSR, ~, flagMSR] = fmincon(@(w) -(w' * muHist) / sqrt(w' * Sigma * w), ones(N,1)/N, [], [], ...
        ones(1,N), 1, lb, ub, [], options);
    if flagMSR <= 0
        warning('Exercise4:msrNoConvergence', 'Historical Max Sharpe: no convergence on %s, previous weights kept.', ...
            char(d, 'dd-MMM-yyyy'));
        wMSR = W_MSR(k-1,:)';
    end
    W_MSR(k,:) = wMSR';
end

%% 4. BL VIEWS AND CONSTRAINED MAX SHARPE -----------------------------------
W = strategyWeights(prm.kappa, prm.theta, Signal, SigmaStore, piStore, W_prior, G, nInit, ...
    prm.c, prm.tau, prm.minEquity, lb, ub, options);

%% 5. BACKTEST: DRIFTING WEIGHTS, TURNOVER AND COSTS ------------------------
W_EW = ones(nDates, N) / N;
labels  = {'Strategy', 'Prior', 'EqualWeight', 'InverseVol', 'MaxSharpeHist'};
targets = {W, W_prior, W_EW, W_IV, W_MSR};
retBt     = ret(effectiveIdx(1):end, :);
btDates   = retDates(effectiveIdx(1):end);
rebalRows = effectiveIdx - effectiveIdx(1) + 1;   % rows of retBt where the weights are reset
nP = numel(targets);
grossRet = cell(nP,1);  netRet = cell(nP,1);  turnover = cell(nP,1);
for p = 1:nP
    [grossRet{p}, netRet{p}, turnover{p}] = runBacktest(targets{p}, retBt, rebalRows, prm.costRate);
end

%% 6. PERFORMANCE METRICS ----------------------------------------------------
Perf = table();
rowNames = {};
for p = 1:nP
    Perf = [Perf; computePerformanceMetrics(grossRet{p}, prm.periodsPerYear, prm.rfAnnual)]; %#ok<AGROW>
    Perf = [Perf; computePerformanceMetrics(netRet{p},   prm.periodsPerYear, prm.rfAnnual)]; %#ok<AGROW>
    rowNames = [rowNames, {[labels{p} ' gross'], [labels{p} ' net']}]; %#ok<AGROW>
end
Perf.Properties.RowNames = rowNames;           % AnnReturn = CAGR
fprintf('\nFull in-sample period %s - %s\n', char(btDates(1), 'dd-MMM-yyyy'), char(btDates(end), 'dd-MMM-yyyy'));
disp(Perf);

% net performance from the first optimised portfolio (without the 2010 warm-up year)
start2 = rebalRows(nInit+1);
Perf2 = table();
for p = 1:nP
    Perf2 = [Perf2; computePerformanceMetrics(netRet{p}(start2:end), prm.periodsPerYear, prm.rfAnnual)]; %#ok<AGROW>
end
Perf2.Properties.RowNames = labels;
fprintf('Net performance from the first optimised portfolio %s\n', char(btDates(start2), 'dd-MMM-yyyy'));
disp(Perf2);

nYears = days(btDates(end) - btDates(1)) / 365.25;
if prm.runHiddenOOS
    % 4d: performance on the hidden period only (same weights, same costs)
    isOOS = btDates >= prm.oosStart;
    PerfOOS = table();  rowOOS = {};
    for p = [1 3]                              % strategy and Equal Weight benchmark
        PerfOOS = [PerfOOS; computePerformanceMetrics(grossRet{p}(isOOS), prm.periodsPerYear, prm.rfAnnual)]; %#ok<AGROW>
        PerfOOS = [PerfOOS; computePerformanceMetrics(netRet{p}(isOOS),   prm.periodsPerYear, prm.rfAnnual)]; %#ok<AGROW>
        rowOOS = [rowOOS, {[labels{p} ' gross'], [labels{p} ' net']}]; %#ok<AGROW>
    end
    PerfOOS.Properties.RowNames = rowOOS;
    fprintf('\nHidden out-of-sample period %s - %s (rules unchanged)\n', ...
        char(min(btDates(isOOS)), 'dd-MMM-yyyy'), char(max(btDates(isOOS)), 'dd-MMM-yyyy'));
    disp(PerfOOS);
    fprintf('Average annual turnover on the hidden period: %.2f\n', ...
        sum(turnover{1}(effectiveDates >= prm.oosStart)) / (days(max(btDates) - min(btDates(isOOS))) / 365.25));
    writetable(PerfOOS, fullfile(tabDir, 'ex4_performance_oos.csv'), 'WriteRowNames', true);
end
annTurnover = cellfun(@(x) sum(x(2:end)) / nYears, turnover);
disp(array2table(annTurnover', 'VariableNames', labels, 'RowNames', {'Average annual turnover'}));
writetable(Perf, fullfile(tabDir, 'ex4_performance.csv'), 'WriteRowNames', true);
writetable(array2table(annTurnover', 'VariableNames', labels), fullfile(tabDir, 'ex4_turnover.csv'));

%% 7. CONSTRAINT ACTIVITY AND CONCENTRATION AT THE DECISION DATES -----------
tol = 1e-4;
decisions = nInit+1:nDates;
Wdec = {W(decisions,:), W_prior(decisions,:)};
activity = zeros(4, 2);
for p = 1:2
    Wd = Wdec{p};
    activity(1,p) = sum(any(Wd >= prm.maxWeight - tol, 2));       % cap 35% (any asset)
    activity(2,p) = sum(Wd * G_equity' <= prm.minEquity + tol);    % equity floor 25%
    activity(3,p) = sum(any(Wd <= tol, 2));                        % zero weight (any asset)
end
% group risk bands (strategy only): RRC computed with the same Sigma as the prior
nG = size(G,1);
atLower = false(numel(decisions), nG);
atUpper = false(numel(decisions), nG);
rbe = zeros(numel(decisions), 2);
dr  = zeros(numel(decisions), 2);
for j = 1:numel(decisions)
    k = decisions(j);
    Sigma = SigmaStore{k};
    w0 = W_prior(k,:)';  w = W(k,:)';
    rrc0 = riskContributions(w0, Sigma);
    rrc  = riskContributions(w, Sigma);
    atLower(j,:) = (G*rrc <= (1-prm.theta) * (G*rrc0) + tol)';
    atUpper(j,:) = (G*rrc >= (1+prm.theta) * (G*rrc0) - tol)';
    rbe(j,:) = [sum((rrc - 1/N).^2), sum((rrc0 - 1/N).^2)];
    dr(j,:)  = [sqrt(diag(Sigma))' * w / sqrt(w' * Sigma * w), sqrt(diag(Sigma))' * w0 / sqrt(w0' * Sigma * w0)];
end
activity(4,:) = [sum(any(atLower | atUpper, 2)), NaN];

fprintf('\nNumber of decision dates (out of %d) with an active constraint\n', numel(decisions));
Activity = array2table(activity, 'VariableNames', {'Strategy', 'Prior'}, ...
    'RowNames', {'Cap 35% (any asset)', 'Equity floor 25%', 'Zero weight (any asset)', 'Any group risk band'});
disp(Activity);
Neff = [1 ./ sum(Wdec{1}.^2, 2), 1 ./ sum(Wdec{2}.^2, 2)];
Concentration = array2table([mean(Neff); min(Neff); mean(rbe); max(rbe); mean(dr)], ...
    'VariableNames', {'Strategy', 'Prior'}, 'RowNames', {'Mean Neff', 'Min Neff', 'Mean RBE', 'Max RBE', 'Mean DR'});
disp(Concentration);
capCount = sum(W(decisions,:) >= prm.maxWeight - tol, 1);
disp('Cap 35% by asset (strategy):');
disp(array2table(capCount(capCount > 0), 'VariableNames', assetNames(capCount > 0)));
disp('Group risk bands (strategy): months at the lower / upper bound');
disp(array2table([sum(atLower)', sum(atUpper)'], 'VariableNames', {'Lower', 'Upper'}, 'RowNames', prm.groupLabels));
writetable([Activity; Concentration], fullfile(tabDir, 'ex4_constraints.csv'), 'WriteRowNames', true);

%% 8. SENSITIVITY TO KAPPA, THETA AND THE MOMENTUM LOOKBACK (4c) -------------
% Net, full in-sample period; skipped in the hidden-OOS run (no re-tuning).
if ~prm.runHiddenOOS
    Sens = zeros(numel(prm.kappaGrid)*numel(prm.thetaGrid), 7);
    r = 0;
    for a = 1:numel(prm.kappaGrid)
        for b = 1:numel(prm.thetaGrid)
            Ws = strategyWeights(prm.kappaGrid(a), prm.thetaGrid(b), Signal, SigmaStore, piStore, W_prior, G, ...
                nInit, prm.c, prm.tau, prm.minEquity, lb, ub, options);
            if prm.kappaGrid(a) == prm.kappa && prm.thetaGrid(b) == min(prm.thetaGrid), W_thetaLow = Ws; end
            if prm.kappaGrid(a) == prm.kappa && prm.thetaGrid(b) == max(prm.thetaGrid), W_thetaHigh = Ws; end
            [~, netS, toS] = runBacktest(Ws, retBt, rebalRows, prm.costRate);
            m = computePerformanceMetrics(netS, prm.periodsPerYear, prm.rfAnnual);
            r = r + 1;
            Sens(r,:) = [prm.kappaGrid(a), prm.thetaGrid(b), m.AnnReturn, m.AnnVol, m.Sharpe, m.MaxDrawdown, ...
                sum(toS(2:end))/nYears];
        end
    end
    Sens = array2table(Sens, 'VariableNames', {'kappa', 'theta', 'CAGR', 'AnnVol', 'Sharpe', 'MaxDrawdown', 'Turnover'});
    disp('Sensitivity (net, 2010-2023)');
    disp(Sens);
    writetable(Sens, fullfile(tabDir, 'ex4_sensitivity.csv'));

    % momentum lookback: 6-1 instead of 12-1 (kappa and theta as in the main strategy)
    W6 = strategyWeights(prm.kappa, prm.theta, Signal6, SigmaStore, piStore, W_prior, G, nInit, ...
        prm.c, prm.tau, prm.minEquity, lb, ub, options);
    [~, net6, to6] = runBacktest(W6, retBt, rebalRows, prm.costRate);
    disp('Momentum 6-1 (net, 2010-2023)');
    disp(computePerformanceMetrics(net6, prm.periodsPerYear, prm.rfAnnual));
    fprintf('Turnover: %.2f\n', sum(to6(2:end))/nYears);
    fprintf('Average L1 distance between the weights with theta = %.2f and %.2f: %.1f%%\n', min(prm.thetaGrid), ...
        max(prm.thetaGrid), 100*mean(sum(abs(W_thetaLow(decisions,:) - W_thetaHigh(decisions,:)), 2)));
end

%% 9. SUPPORTING STATISTICS QUOTED IN THE REPORT -----------------------------
fprintf('\n---------- Supporting statistics quoted in the report ----------\n');
% signal: hit rate of the sign of the 12-1 return on the next month's return, winsorised share
iForm = arrayfun(@(d) find(dates == d, 1), formationDates);
nextRet = prices(iForm(decisions(1:end-1)+1),:) ./ prices(iForm(decisions(1:end-1)),:) - 1;
hit = mean(sign(Mom12(decisions(1:end-1),:)) == sign(nextRet), 1);
fprintf('Sign of 12-1 return = sign of next month return: %.0f%% to %.0f%% of the months across assets\n', ...
    100*min(hit), 100*max(hit));
fprintf('Winsorised signal observations: %.1f%%\n', 100*mean(abs(SignalRaw(decisions,:)) > prm.signalCap, 'all'));
% monthly net returns: beat rate against the prior
monthKey = year(btDates)*12 + month(btDates);
[gm, uKey] = findgroups(monthKey);
monthly = cell2mat(cellfun(@(x) splitapply(@(r) prod(1 + r) - 1, x, gm), netRet', 'UniformOutput', false));
optimised = uKey >= monthKey(rebalRows(nInit+1));
fprintf('Strategy beats the prior in %.0f%% of the months (from %s)\n', ...
    100*mean(monthly(optimised, 1) > monthly(optimised, 2)), char(btDates(rebalRows(nInit+1)), 'dd-MMM-yyyy'));
% the 10% worst months of the Equal Weight benchmark (common sell-offs): average loss of each rule
nWorst = ceil(0.10 * size(monthly, 1));
[~, iWorstEW] = mink(monthly(:,3), nWorst);
disp(array2table(100*mean(monthly(iWorstEW,:), 1), 'VariableNames', labels, ...
    'RowNames', {'Equal Weight 10% worst months (net, %)'}));
% calendar-year 2022 (net)
is2022 = year(btDates) == 2022;
r2022 = cellfun(@(x) prod(1 + x(is2022)) - 1, netRet)';
disp(array2table(100*r2022, 'VariableNames', labels, 'RowNames', {'Net return 2022 (%)'}));
if exist('net6', 'var'), fprintf('Momentum 6-1, net return 2022: %.1f%%\n', 100*(prod(1 + net6(is2022)) - 1)); end
% allocation of the strategy and of the prior at the decision dates
iFI = G(2,:) + G(3,:);
fprintf('Average L1 distance strategy - prior: %.1f%%\n', 100*mean(sum(abs(W(decisions,:) - W_prior(decisions,:)), 2)));
fprintf('Average group weights of the strategy (%%): %s\n', mat2str(round(100*mean(W(decisions,:) * G', 1), 1)));
fprintf('Fixed income of the strategy: %.0f%% to %.0f%%; of the prior: average %.0f%%\n', ...
    100*min(W(decisions,:) * iFI'), 100*max(W(decisions,:) * iFI'), 100*mean(W_prior(decisions,:) * iFI'));
f2022 = find(year(formationDates) == 2021 & month(formationDates) == 12, 1): ...
        find(year(formationDates) == 2022 & month(formationDates) == 12, 1);
fprintf('Fixed income of the strategy, formation dates Dec-2021 .. Dec-2022 (%%): %s\n', ...
    mat2str(round(100*(W(f2022,:) * iFI')', 0)));

%% 10. FIGURES AND FIGURE DATA ------------------------------------------------
% The figure of the report is drawn from these tables (report_src/figs.py).
groupW  = W(decisions,:) * G';
groupW0 = W_prior(decisions,:) * G';
decDates = formationDates(decisions);
wealth = cellfun(@(x) cumprod(1 + x), netRet(1:3), 'UniformOutput', false);
btDates.Format = 'yyyy-MM-dd';  decDates.Format = 'yyyy-MM-dd';
writetable(table(btDates, wealth{1}, wealth{2}, wealth{3}, ...
    'VariableNames', {'Date', 'Strategy', 'Prior', 'EqualWeight'}), ...
    fullfile(tabDir, 'ex4_wealth.csv'));
writetable([table(decDates, 'VariableNames', {'Date'}), array2table([100*groupW, 100*groupW0], 'VariableNames', ...
    {'Eq', 'Gov', 'Cred', 'Real', 'Eq0', 'Gov0', 'Cred0', 'Real0'})], fullfile(tabDir, 'ex4_groups.csv'));
firstOptimised = effectiveDates(nInit+1);  firstOptimised.Format = 'yyyy-MM-dd';
writetable(table(firstOptimised, 'VariableNames', {'FirstOptimised'}), fullfile(tabDir, 'ex4_first.csv'));

colStrategy = [0 0.45 0.74];
colPrior    = [0.85 0.33 0.10];
colEW       = [0.5 0.5 0.5];
plotOrder  = [3 2 1];                          % Equal Weight, Prior, Strategy
plotColors = {colStrategy, colPrior, colEW};
plotLabels = {'Strategy', 'Prior', 'Equal Weight'};
fig = figure('Units', 'centimeters', 'Position', [2 2 8.6 7.1]);
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
nexttile([2 1]); hold on; grid on; box on;
for p = plotOrder
    plot(btDates, wealth{p}, 'LineWidth', 1, 'Color', plotColors{p});
end
xline(effectiveDates(nInit+1), ':k');
ylabel('Wealth (net)');
legend(plotLabels(plotOrder), 'Location', 'northwest');
set(gca, 'XTickLabel', [], 'FontSize', 7);
nexttile; hold on; grid on; box on;
for p = plotOrder
    plot(btDates, 100 * (wealth{p} ./ max(cummax(wealth{p}), 1) - 1), 'LineWidth', 1, 'Color', plotColors{p});
end
ylabel('Drawdown (%)');
set(gca, 'FontSize', 7);
saveFigure(fig, figDir, 'ex4_wealth');

fig = figure('Units', 'centimeters', 'Position', [2 2 8.6 7.1]); hold on; box on;
area(decDates, 100 * groupW, 'FaceAlpha', 0.75, 'EdgeColor', 'none');
cumPrior = 100 * cumsum(groupW0, 2);
plot(decDates, cumPrior(:,1:end-1), '--k', 'LineWidth', 0.7);
ylim([0 100]);
xlim([decDates(1) decDates(end)]);
ylabel('Weight (%)');
legend(prm.groupLabels, 'Location', 'southoutside', 'NumColumns', 2, 'Box', 'off');
set(gca, 'FontSize', 7);
saveFigure(fig, figDir, 'ex4_groups');

%% 11. EXPORT: DYNAMIC_WEIGHTS AND INFO OF THE WORKBOOK -----------------------
% The workbook already contains STATIC_WEIGHTS (Exercise3_RiskBased.m).
weightsFile = fullfile(resDir, 'Group03_Weights.xlsx');
nRows = writeDynamicWeights(weightsFile, prm.ids, formationDates, effectiveDates, assetNames, W);
fprintf('DYNAMIC_WEIGHTS: %d rows written to %s\n', nRows, weightsFile);

%% 12. SAVE -------------------------------------------------------------------
ex4.prm            = prm;
ex4.assetNames     = assetNames;
ex4.formationDates = formationDates;
ex4.effectiveDates = effectiveDates;
ex4.nInit          = nInit;
ex4.W              = W;
ex4.W_prior        = W_prior;
ex4.W_IV           = W_IV;
ex4.W_MSR          = W_MSR;
ex4.Signal         = Signal;
ex4.G              = G;
ex4.btDates        = btDates;
ex4.grossRet       = grossRet;
ex4.netRet         = netRet;
ex4.turnover       = turnover;
ex4.labels         = labels;
ex4.perf           = Perf;
ex4.activity       = Activity;
ex4.concentration  = Concentration;
save(fullfile(resDir, 'ex4_strategy.mat'), 'ex4');
fprintf('Saved results/ex4_strategy.mat\n');
