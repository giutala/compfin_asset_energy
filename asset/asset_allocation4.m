%% Exercise 4 - BL momentum views on an ERC prior with group risk bands
% Group 03, Version A (Computational Finance - Asset Management 2026/27).
% Dynamic strategy, rebalanced monthly; backtest on 2010-2023 (4b-4c) and, with
% runHiddenOOS = true, the same rules applied unchanged to the hidden period (4d).
% Run asset_allocation1_3.m first: it creates output/Group03_Weights.xlsx (STATIC_WEIGHTS),
% to which this script adds DYNAMIC_WEIGHTS and the INFO row.
% Requires the Optimization Toolbox (fmincon); run on R2024b.
clear; close all; clc;

%% 1. Settings
codeDir = fileparts(mfilename('fullpath'));
if isempty(codeDir), codeDir = pwd; end
candidates = {codeDir, fullfile(codeDir, 'data'), fullfile(codeDir, '..', 'data')};
hasData = cellfun(@(d) isfile(fullfile(d, 'Exam_Asset_Prices.xlsx')), candidates);
if ~any(hasData)
    error('Exam_Asset_Prices.xlsx not found in the code folder, in code/data or in ../data.');
end
dataDir = candidates{find(hasData, 1)};
outDir  = fullfile(codeDir, 'output');
if ~isfolder(outDir), mkdir(outDir); end

% 4d: set to true once Exam_Asset_Prices_HiddenOOS.xlsx is released (put it next to
% Exam_Asset_Prices.xlsx). Methodology, parameters and constraints are NOT changed: the
% hidden prices are appended to the in-sample ones and the same monthly rule is run on
% the whole history; performance is then also reported on the hidden period alone.
runHiddenOOS = false;
hiddenFile   = 'Exam_Asset_Prices_HiddenOOS.xlsx';
oosStart     = datetime(2024, 1, 1);

periodsPerYear = 252;
rfAnnual = 0;
lookbackMonths = 12;          % covariance, volatility and momentum use the last 12 calendar months
maxWeight = 0.35;             % 0 <= w_i <= 35%
minEquity = 0.25;             % equity floor: one quarter of capital
kappa = 0.10;                 % view intensity
theta = 0.30;                 % relative width of the group risk bands
marketRiskPremium = 0.05;
c = 1;                        % view confidence
tau = 1/periodsPerYear;       % one year of daily data
costRate = 0.0010;            % 10 bps x turnover

%% 2. Data
TBL = readtable(fullfile(dataDir, 'Exam_Asset_Prices.xlsx'), 'Sheet', 'Sheet1', 'VariableNamingRule', 'preserve');
rawDates = TBL{:,1};
assetNames = TBL.Properties.VariableNames(2:end);
prices = TBL{:,2:end};

if isdatetime(rawDates)
    dates = rawDates;
elseif isnumeric(rawDates)
    dates = datetime(rawDates, 'ConvertFrom', 'excel');
else
    dates = datetime(rawDates);
end

validRows = ~any(ismissing(prices), 2);
dates = dates(validRows);
prices = prices(validRows,:);

if runHiddenOOS
    [dates, prices] = appendHiddenPrices(dates, prices, assetNames, fullfile(dataDir, hiddenFile));
end

% daily simple returns, each assigned to its ending date
ret = prices(2:end,:) ./ prices(1:end-1,:) - 1;
retDates = dates(2:end);
[T, N] = size(ret);

% groups from the mapping file
map = readtable(fullfile(dataDir, 'Exam_Asset_Mapping.xlsx'), 'Sheet', 'Mapping');
groupNames = {'Equity','Government Bonds','Credit','Real Assets'};
G = zeros(numel(groupNames), N);                     % one row per group: G*w = group weights
for g = 1:numel(groupNames)
    G(g, ismember(assetNames, map.Asset(strcmp(map.Group, groupNames{g})))) = 1;
end
G_equity = G(1,:);

%% 3. Rebalancing dates
% Formation date = last trading day of each month (information used up to that day)
% Effective date = next trading day (first day the new weights are held)
monthId = year(retDates)*12 + month(retDates);
monthEndIdx = find([diff(monthId) ~= 0; true]);      % rows of the last trading day of each month
monthsElapsed = monthId(monthEndIdx) - monthId(1);

% optimised dates: 12 months of history and a next trading day
formIdx = monthEndIdx(monthsElapsed >= lookbackMonths-1 & monthEndIdx < T);

% initial allocation: Equal Weight, rebalanced monthly, until 12 months of data are available
% (first formation date = first price date, no information used; first effective date = first return date)
ewIdx = monthEndIdx(monthEndIdx < formIdx(1));
formationDates = [dates(1); retDates(ewIdx); retDates(formIdx)];
effectiveIdx = [1; ewIdx+1; formIdx+1];              % rows of retDates
effectiveDates = retDates(effectiveIdx);
nInit = 1 + numel(ewIdx);                            % number of Equal Weight dates
nDates = numel(formationDates);

fprintf('First formation date: %s -> effective %s\n', datestr(formationDates(1)), datestr(effectiveDates(1)));
fprintf('Last formation date:  %s -> effective %s\n', datestr(formationDates(end)), datestr(effectiveDates(end)));
fprintf('Number of rebalances: %d\n', nDates);

%% 4. Monthly loop - risk model, ERC prior, momentum signal
% these inputs do not depend on kappa and theta: they are computed once and stored
lb = zeros(N,1);
ub = maxWeight * ones(N,1);
Aeq = ones(1,N);
beq = 1;
options = optimoptions('fmincon', 'Display', 'off', 'Algorithm', 'sqp', ...
    'ConstraintTolerance', 1e-10, 'OptimalityTolerance', 1e-10, ...
    'StepTolerance', 1e-12, 'MaxIterations', 2000, 'MaxFunctionEvaluations', 1e5);

W_prior = nan(nDates, N);
Signal  = nan(nDates, N);
Signal6 = nan(nDates, N);                            % 6-1 momentum (sensitivity only)
Mom12   = nan(nDates, N);                            % raw 12-1 return (diagnostics only)
SignalRaw = nan(nDates, N);                          % signal before winsorisation (diagnostics only)
W_prior(1:nInit,:) = 1/N;                            % initial dates: Equal Weight
SigmaStore = cell(nDates, 1);
piStore = cell(nDates, 1);

% comparison rules (same dates, same cap; Equal Weight on the initial dates)
W_IV  = W_prior;                                     % inverse volatility
W_MSR = W_prior;                                     % historical Max Sharpe

for k = nInit+1:nDates
    d = formationDates(k);

    % risk model: daily returns of the last 12 calendar months up to the formation date
    monthStart  = dateshift(d, 'start', 'month');
    windowStart = monthStart - calmonths(lookbackMonths-1);
    retWindow = ret(retDates >= windowStart & retDates <= d, :);
    Sigma = cov(retWindow) * periodsPerYear;
    Sigma = (Sigma + Sigma')/2;
    assetVol = sqrt(diag(Sigma));

    % prior: ERC under the mandate (non-convex -> multi-start, keep the best)
    rrcFunction  = @(w) (w .* (Sigma*w)) / (w' * Sigma * w);
    ercObjective = @(w) sum((rrcFunction(w) - 1/N).^2);
    starts = [ones(N,1)/N, (1./assetVol)/sum(1./assetVol), W_prior(k-1,:)'];
    bestValue = Inf;
    for j = 1:size(starts,2)
        [wTry, valTry, flagTry] = fmincon(ercObjective, starts(:,j), -G_equity, -minEquity, ...
            Aeq, beq, lb, ub, [], options);
        if flagTry > 0 && valTry < bestValue
            bestValue = valTry;  w0 = wTry;
        end
    end
    if isinf(bestValue)
        warning('ERC prior: no start converged on %s, previous prior kept.', datestr(d));
        w0 = W_prior(k-1,:)';                        % feasible: satisfies the cap and the equity floor
    end
    W_prior(k,:) = w0';

    % equilibrium returns implied by the prior
    lambda = marketRiskPremium / (w0' * Sigma * w0);
    piEq = lambda * Sigma * w0;

    % momentum 12-1, risk-adjusted, relative to the cross-sectional average
    iStart = find(dates < windowStart, 1, 'last');  if isempty(iStart), iStart = 1; end
    iSkip  = find(dates < monthStart, 1, 'last');
    pStart = prices(iStart,:);                       % price 12 months ago
    pSkip  = prices(iSkip,:);                        % price 1 month ago
    m = (pSkip ./ pStart - 1)' ./ assetVol;          % return from t-12m to t-1m per unit of risk
    Signal(k,:) = min(max(m - mean(m), -2), 2)';     % relative signal, winsorised at +-2
    Mom12(k,:) = pSkip ./ pStart - 1;
    SignalRaw(k,:) = (m - mean(m))';

    % 6-1 momentum, same construction
    i6 = find(dates < monthStart - calmonths(5), 1, 'last');  if isempty(i6), i6 = 1; end
    m6 = (pSkip ./ prices(i6,:) - 1)' ./ assetVol;
    Signal6(k,:) = min(max(m6 - mean(m6), -2), 2)';

    SigmaStore{k} = Sigma;
    piStore{k} = piEq;

    % inverse volatility (below the 35% cap in all months)
    W_IV(k,:) = ((1./assetVol) / sum(1./assetVol))';
    % Max Sharpe with the historical mean of the same 12-month window, long-only, cap 35%
    muHist = mean(retWindow, 1)' * periodsPerYear;
    [wMSR, ~, flagMSR] = fmincon(@(w) -(w' * muHist) / sqrt(w' * Sigma * w), ones(N,1)/N, [], [], ...
        Aeq, beq, lb, ub, [], options);
    if flagMSR <= 0
        warning('Historical Max Sharpe: no convergence on %s, previous weights kept.', datestr(d));
        wMSR = W_MSR(k-1,:)';
    end
    W_MSR(k,:) = wMSR';
end

%% 5. BL views and constrained Max Sharpe
W = strategyWeights(kappa, theta, Signal, SigmaStore, piStore, W_prior, G, nInit, ...
    c, tau, minEquity, lb, ub, options);

%% 6. Backtest: daily returns with drifting weights, turnover and costs
% target weights are set on each effective date and then drift with returns;
% turnover = sum_i |w_target - w_before|, with w_before the drifted weights;
% cost = 10 bps x turnover, paid on the effective date (initial entry ignored)
W_EW = ones(nDates, N) / N;
labels = {'Strategy','Prior','EqualWeight','InverseVol','MaxSharpeHist'};
targets = {W, W_prior, W_EW, W_IV, W_MSR};

retBt = ret(effectiveIdx(1):end, :);
btDates = retDates(effectiveIdx(1):end);
rebalRows = effectiveIdx - effectiveIdx(1) + 1;      % rows of retBt where weights are reset

nP = numel(targets);
grossRet = cell(nP,1);  netRet = cell(nP,1);  turnover = cell(nP,1);
for p = 1:nP
    [grossRet{p}, netRet{p}, turnover{p}] = runBacktest(targets{p}, retBt, rebalRows, costRate);
end

%% 7. Performance metrics
Perf = table();
rowNames = {};
for p = 1:nP
    Perf = [Perf; computePerformanceMetrics(grossRet{p}, periodsPerYear, rfAnnual)];
    Perf = [Perf; computePerformanceMetrics(netRet{p},   periodsPerYear, rfAnnual)];
    rowNames = [rowNames, {[labels{p} ' gross'], [labels{p} ' net']}];
end
Perf.Properties.RowNames = rowNames;                 % AnnReturn = CAGR
fprintf('\nFull in-sample period %s - %s\n', datestr(btDates(1)), datestr(btDates(end)));
disp(Perf);

% net performance from the first optimised portfolio
start2 = rebalRows(nInit+1);
Perf2 = table();
for p = 1:nP
    Perf2 = [Perf2; computePerformanceMetrics(netRet{p}(start2:end), periodsPerYear, rfAnnual)];
end
Perf2.Properties.RowNames = labels;
fprintf('Net performance from the first optimised portfolio %s\n', datestr(btDates(start2)));
disp(Perf2);

nYears = days(btDates(end) - btDates(1)) / 365.25;

if runHiddenOOS
    % 4d: performance on the hidden period only (same weights, same costs)
    isOOS = btDates >= oosStart;
    PerfOOS = table();  rowOOS = {};
    for p = [1 3]                                    % strategy and Equal Weight benchmark
        PerfOOS = [PerfOOS; computePerformanceMetrics(grossRet{p}(isOOS), periodsPerYear, rfAnnual)];
        PerfOOS = [PerfOOS; computePerformanceMetrics(netRet{p}(isOOS),   periodsPerYear, rfAnnual)];
        rowOOS = [rowOOS, {[labels{p} ' gross'], [labels{p} ' net']}];
    end
    PerfOOS.Properties.RowNames = rowOOS;
    fprintf('\nHidden out-of-sample period %s - %s (rules unchanged)\n', datestr(min(btDates(isOOS))), datestr(max(btDates(isOOS))));
    disp(PerfOOS);
    fprintf('Average annual turnover on the hidden period: %.2f\n', ...
        sum(turnover{1}(effectiveDates >= oosStart)) / (days(max(btDates) - min(btDates(isOOS))) / 365.25));
end
annTurnover = cellfun(@(x) sum(x(2:end)) / nYears, turnover);
disp(array2table(annTurnover', 'VariableNames', labels, 'RowNames', {'Average annual turnover'}));

%% 8. Constraint activity and concentration at the decision dates
tol = 1e-4;
decisions = nInit+1:nDates;
Wdec = {W(decisions,:), W_prior(decisions,:)};
activity = zeros(4, 2);
for p = 1:2
    Wd = Wdec{p};
    activity(1,p) = sum(any(Wd >= maxWeight - tol, 2));          % cap 35% (any asset)
    activity(2,p) = sum(Wd * G_equity' <= minEquity + tol);       % equity floor 25%
    activity(3,p) = sum(any(Wd <= tol, 2));                       % zero weight (any asset)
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
    rrc0 = (w0 .* (Sigma*w0)) / (w0' * Sigma * w0);
    rrc  = (w  .* (Sigma*w))  / (w'  * Sigma * w);
    atLower(j,:) = (G*rrc <= (1-theta) * (G*rrc0) + tol)';
    atUpper(j,:) = (G*rrc >= (1+theta) * (G*rrc0) - tol)';
    % risk-budget error and diversification ratio
    rbe(j,:) = [sum((rrc - 1/N).^2), sum((rrc0 - 1/N).^2)];
    dr(j,:)  = [sqrt(diag(Sigma))' * w / sqrt(w' * Sigma * w), sqrt(diag(Sigma))' * w0 / sqrt(w0' * Sigma * w0)];
end
activity(4,:) = [sum(any(atLower | atUpper, 2)), NaN];

fprintf('\nNumber of decision dates (out of %d) with an active constraint\n', numel(decisions));
disp(array2table(activity, 'VariableNames', {'Strategy','Prior'}, ...
    'RowNames', {'Cap 35% (any asset)','Equity floor 25%','Zero weight (any asset)','Any group risk band'}));

Neff = [1 ./ sum(Wdec{1}.^2, 2), 1 ./ sum(Wdec{2}.^2, 2)];
Concentration = [mean(Neff); min(Neff); mean(rbe); max(rbe); mean(dr)];
disp(array2table(Concentration, 'VariableNames', {'Strategy','Prior'}, ...
    'RowNames', {'Mean Neff','Min Neff','Mean RBE','Max RBE','Mean DR'}));

capCount = sum(W(decisions,:) >= maxWeight - tol, 1);
disp('Cap 35% by asset (strategy):');
disp(array2table(capCount(capCount > 0), 'VariableNames', assetNames(capCount > 0)));

disp('Group risk bands (strategy): months at the lower / upper bound');
disp(array2table([sum(atLower)', sum(atUpper)'], 'VariableNames', {'Lower','Upper'}, 'RowNames', groupNames));

%% 9. Sensitivity to kappa and theta (net, full in-sample period; skipped in the hidden-OOS run)
if ~runHiddenOOS
kappaGrid = [0.05; 0.10; 0.20];
thetaGrid = [0.15; 0.25; 0.30; 0.50];
Sens = zeros(numel(kappaGrid)*numel(thetaGrid), 7);
r = 0;
for a = 1:numel(kappaGrid)
    for b = 1:numel(thetaGrid)
        Ws = strategyWeights(kappaGrid(a), thetaGrid(b), Signal, SigmaStore, piStore, W_prior, G, nInit, ...
            c, tau, minEquity, lb, ub, options);
        if kappaGrid(a) == kappa && thetaGrid(b) == min(thetaGrid), W_thetaLow = Ws; end
        if kappaGrid(a) == kappa && thetaGrid(b) == max(thetaGrid), W_thetaHigh = Ws; end
        [~, netS, toS] = runBacktest(Ws, retBt, rebalRows, costRate);
        m = computePerformanceMetrics(netS, periodsPerYear, rfAnnual);
        r = r + 1;
        Sens(r,:) = [kappaGrid(a), thetaGrid(b), m.AnnReturn, m.AnnVol, m.Sharpe, m.MaxDrawdown, sum(toS(2:end))/nYears];
    end
end
disp('Sensitivity (net, 2010-2023)');
disp(array2table(Sens, 'VariableNames', {'kappa','theta','CAGR','AnnVol','Sharpe','MaxDrawdown','Turnover'}));

% momentum lookback: 6-1 instead of 12-1 (kappa and theta as in the main strategy)
W6 = strategyWeights(kappa, theta, Signal6, SigmaStore, piStore, W_prior, G, nInit, ...
    c, tau, minEquity, lb, ub, options);
[~, net6, to6] = runBacktest(W6, retBt, rebalRows, costRate);
disp('Momentum 6-1 (net, 2010-2023)');
disp(computePerformanceMetrics(net6, periodsPerYear, rfAnnual));
fprintf('Turnover: %.2f\n', sum(to6(2:end))/nYears);
fprintf('Average L1 distance between the weights with theta = %.2f and %.2f: %.1f%%\n', min(thetaGrid), ...
    max(thetaGrid), 100*mean(sum(abs(W_thetaLow(decisions,:) - W_thetaHigh(decisions,:)), 2)));
end

%% 9b. Supporting statistics quoted in the text of the report
fprintf('\n---------- Supporting statistics quoted in the report ----------\n');
% signal: hit rate of the sign of the 12-1 return on the next month's return, winsorised share
iForm = arrayfun(@(d) find(dates == d, 1), formationDates);
nextRet = prices(iForm(decisions(1:end-1)+1),:) ./ prices(iForm(decisions(1:end-1)),:) - 1;
hit = mean(sign(Mom12(decisions(1:end-1),:)) == sign(nextRet), 1);
fprintf('Sign of 12-1 return = sign of next month return: %.0f%% to %.0f%% of the months across assets\n', ...
    100*min(hit), 100*max(hit));
fprintf('Winsorised signal observations: %.1f%%\n', 100*mean(abs(SignalRaw(decisions,:)) > 2, 'all'));
% monthly net returns: beat rate against the prior
monthKey = year(btDates)*12 + month(btDates);
[gm, uKey] = findgroups(monthKey);                  % uKey: sorted months, one row each
monthly = cell2mat(cellfun(@(x) splitapply(@(r) prod(1 + r) - 1, x, gm), netRet', 'UniformOutput', false));
optimised = uKey >= monthKey(rebalRows(nInit+1));    % months from the first optimised portfolio
fprintf('Strategy beats the prior in %.0f%% of the months (from %s)\n', ...
    100*mean(monthly(optimised, 1) > monthly(optimised, 2)), datestr(btDates(rebalRows(nInit+1))));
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
f2022 = find(year(formationDates) == 2021 & month(formationDates) == 12, 1):find(year(formationDates) == 2022 & month(formationDates) == 12, 1);
fprintf('Fixed income of the strategy, formation dates Dec-2021 .. Dec-2022 (%%): %s\n', mat2str(round(100*(W(f2022,:) * iFI')', 0)));

%% 10. Figures
colStrategy = [0 0.45 0.74];
colPrior    = [0.85 0.33 0.10];
colEW       = [0.5 0.5 0.5];

% wealth and drawdown (net of costs)
figure('Units', 'centimeters', 'Position', [2 2 8.6 7.1]);
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
plotOrder = [3 2 1];                                  % Equal Weight, Prior, Strategy
plotColors = {colStrategy, colPrior, colEW};
plotLabels = {'Strategy', 'Prior', 'Equal Weight'};
wealth = cellfun(@(x) cumprod(1 + x), netRet(1:3), 'UniformOutput', false);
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
exportgraphics(gcf, fullfile(outDir, 'fig_ex4_wealth.pdf'), 'ContentType', 'vector');

% asset-class weights at each decision date: strategy (areas) and prior (dashed lines)
groupW  = W(decisions,:) * G';
groupW0 = W_prior(decisions,:) * G';
decDates = formationDates(decisions);
figure('Units', 'centimeters', 'Position', [2 2 8.6 7.1]); hold on; box on;
area(decDates, 100 * groupW, 'FaceAlpha', 0.75, 'EdgeColor', 'none');
cumPrior = 100 * cumsum(groupW0, 2);
plot(decDates, cumPrior(:,1:end-1), '--k', 'LineWidth', 0.7);
ylim([0 100]);
xlim([decDates(1) decDates(end)]);
ylabel('Weight (%)');
legend(groupNames, 'Location', 'southoutside', 'NumColumns', 2, 'Box', 'off');
set(gca, 'FontSize', 7);
exportgraphics(gcf, fullfile(outDir, 'fig_ex4_groups.pdf'), 'ContentType', 'vector');

%% 11. Export: DYNAMIC_WEIGHTS and INFO in the weights file
% the file already contains STATIC_WEIGHTS (Exercises 1-3)
weightsFile = fullfile(outDir, 'Group03_Weights.xlsx');
if ~isfile(weightsFile)
    error('%s not found: run asset_allocation1_3.m first.', weightsFile);
end

nRows = nDates * N;
rowDate = repelem((1:nDates)', N);                    % date index of each row
rowAsset = repmat((1:N)', nDates, 1);                 % asset index of each row
Wexp = W';
formationDates.Format = 'yyyy-MM-dd';  effectiveDates.Format = 'yyyy-MM-dd';
Dynamic = table(repmat("Group03", nRows, 1), repmat("A", nRows, 1), repmat("E4_STRATEGY", nRows, 1), ...
    formationDates(rowDate), effectiveDates(rowDate), string(assetNames(rowAsset))', Wexp(:), ...
    'VariableNames', {'Group_ID','Version','Strategy_ID','Formation_Date','Effective_From','Asset','Weight'});

writetable(Dynamic, weightsFile, 'Sheet', 'DYNAMIC_WEIGHTS', 'Range', 'A1');
writecell({'Dynamic', 'Monthly'}, weightsFile, 'Sheet', 'INFO', 'Range', 'C2');
fprintf('DYNAMIC_WEIGHTS: %d rows written to %s\n', nRows, weightsFile);


%% Local functions
function W = strategyWeights(kappa, theta, Signal, SigmaStore, piStore, W_prior, G, nInit, ...
    c, tau, minEquity, lb, ub, options)
% Black-Litterman with one absolute momentum view per asset, then Max Sharpe on the
% posterior under the mandate and relative bands on the group risk contributions
    [nDates, N] = size(W_prior);
    W = nan(nDates, N);
    W(1:nInit,:) = 1/N;                               % initial dates: Equal Weight
    Aeq = ones(1,N);  beq = 1;
    G_equity = G(1,:);

    for k = nInit+1:nDates
        Sigma = SigmaStore{k};  piEq = piStore{k};
        w0 = W_prior(k,:)';  S = Signal(k,:)';
        assetVol = sqrt(diag(Sigma));
        rrcFunction = @(w) (w .* (Sigma*w)) / (w' * Sigma * w);

        % views: Q = pi + kappa * sigma * S
        P = eye(N);
        Q = piEq + kappa * assetVol .* S;
        Omega = c * tau * diag(diag(P * Sigma * P'));

        % BL posterior
        priorMeanCov = tau * Sigma;
        middle = P * priorMeanCov * P' + Omega;
        muBL = piEq + priorMeanCov * P' * (middle \ (Q - P*piEq));
        M = priorMeanCov - priorMeanCov * P' * (middle \ (P*priorMeanCov));
        SigmaBL = Sigma + (M + M')/2;

        % group risk bands around the prior: (1-theta) r0_g <= RRC_g(w) <= (1+theta) r0_g
        r0 = G * rrcFunction(w0);
        bands = @(w) deal([(1-theta)*r0 - G*rrcFunction(w); G*rrcFunction(w) - (1+theta)*r0], []);

        % Max Sharpe on the BL posterior under mandate and risk bands
        negSharpe = @(w) -(w' * muBL) / sqrt(w' * SigmaBL * w);
        starts = [w0, W(k-1,:)'];
        bestValue = Inf;
        for j = 1:size(starts,2)
            [wTry, valTry, flagTry] = fmincon(negSharpe, starts(:,j), -G_equity, -minEquity, ...
                Aeq, beq, lb, ub, bands, options);
            if flagTry > 0 && valTry < bestValue
                bestValue = valTry;  W(k,:) = wTry';
            end
        end
        if isinf(bestValue)
            warning('Max Sharpe with risk bands: no start converged at date %d, prior kept.', k);
            W(k,:) = w0';                             % feasible: the prior satisfies every constraint and band
        end
    end

    % remove numerical noise and renormalise; then clip the solver's ~1e-16 overshoot of the
    % cap (clipping after renormalising keeps every weight <= cap; the sum stays 1 within 1e-15)
    W(abs(W) <= 1e-8) = 0;
    W = W ./ sum(W, 2);
    W = min(W, ub');
end

function [gross, net, turnover] = runBacktest(Wt, retBt, rebalRows, costRate)
% daily portfolio returns with weights reset at each rebalancing row and drifting in between
    nObs = size(retBt, 1);
    gross = zeros(nObs, 1);
    net = zeros(nObs, 1);
    turnover = zeros(numel(rebalRows), 1);
    isRebal = false(nObs, 1);  isRebal(rebalRows) = true;
    k = 0;  w = [];
    for t = 1:nObs
        cost = 0;
        if isRebal(t)                                  % rebalance before the day's return
            k = k + 1;
            wTarget = Wt(k,:)';
            if ~isempty(w)                             % initial entry cost ignored
                turnover(k) = sum(abs(wTarget - w));
                cost = costRate * turnover(k);
            end
            w = wTarget;
        end
        r = retBt(t,:)';
        rp = w' * r;
        gross(t) = rp;
        net(t) = rp - cost;
        w = w .* (1 + r) / (1 + rp);                   % weights drift with returns
    end
end

function [dates, prices] = appendHiddenPrices(dates, prices, assetNames, hiddenPath)
% append the hidden-period prices (4d), chaining the index levels at the junction
    if ~isfile(hiddenPath)
        error('Hidden-period file %s not found.', hiddenPath);
    end
    H = readtable(hiddenPath, 'VariableNamingRule', 'preserve');
    hDates = H{:,1};
    if ~isdatetime(hDates)
        if isnumeric(hDates), hDates = datetime(hDates, 'ConvertFrom', 'excel'); else, hDates = datetime(hDates); end
    end
    [ok, loc] = ismember(assetNames, H.Properties.VariableNames);
    if ~all(ok)
        error('The hidden file does not contain all the assets.');
    end
    hPrices = H{:, loc};
    keep = ~any(ismissing(hPrices), 2);
    hDates = hDates(keep);  hPrices = hPrices(keep,:);
    iOverlap = find(hDates == dates(end), 1);
    if ~isempty(iOverlap)
        scale = prices(end,:) ./ hPrices(iOverlap,:);      % same index, possibly rebased
    else
        % no common date: the indices are assumed to continue the in-sample levels,
        % unless they were rebased (first level far from the last in-sample level)
        scale = ones(1, numel(assetNames));
        if any(abs(hPrices(1,:) ./ prices(end,:) - 1) > 0.2)
            warning(['Hidden prices look rebased and share no date with the in-sample file: ' ...
                     'the first hidden-day return is set to zero.']);
            scale = prices(end,:) ./ hPrices(1,:);
        end
    end
    isNew = hDates > dates(end);
    dates  = [dates; hDates(isNew)];
    prices = [prices; hPrices(isNew,:) .* scale];
    fprintf('Hidden period appended: %d new days, %s - %s\n', sum(isNew), datestr(min(hDates(isNew))), datestr(max(hDates(isNew))));
end
