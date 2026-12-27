%% =========================================================================
%  EXERCISE 1 - MEAN-VARIANCE ALLOCATION AND ROBUSTNESS
%  Computational Finance 2026-2027 - Asset management exam, Group 03, Version A
%
%  QUESTIONS (exam text)
%    1a  Efficient frontier with annualised Estimation-Period moments:
%        fully invested, long-only, w_i <= 30%. Report the GMV
%        (E1_GMV_BASE) and Maximum Sharpe (E1_MAXSHARPE_BASE) portfolios.
%    1b  Multi-asset mandate: Equity 35-60%, Government Bonds >= 15%,
%        Credit <= 30%, Real Assets 10-25%, w_i <= 22.5%. Report the
%        Maximum Sharpe portfolio (E1_MAXSHARPE_MANDATE), the binding
%        constraints and the change with respect to 1a.
%    1c  Bootstrap-resampled Maximum Sharpe allocation (100 samples of days
%        with replacement, rng(2026,'twister'), mandate of 1b), defined as
%        the average of the sample weights (E1_MAXSHARPE_RESAMPLED), compared
%        with 1b in concentration, expected risk/return and realised
%        Evaluation-Period performance.
%  ANSWERS (developed below and in Sec. 1 of the report)
%    1a  GMV vol 2.81%, Maximum Sharpe 2.92%: both hold 60% in Credit,
%        whose indices have the highest stand-alone Sharpe ratios.
%    1b  The Credit cap and the Equity and Real Assets floors bind; the
%        expected Sharpe ratio falls from 2.44 to 1.51, N_eff rises to 5.8.
%    1c  N_eff from 5.8 to 7.1, L1 distance 23.5% from 1b; similar realised
%        performance (CAGR 5.53% against 6.09%).
%
%  INPUT : data/Exam_Asset_Prices.xlsx, data/Exam_Asset_Mapping.xlsx
%  OUTPUT: results/ex1_meanvariance.mat, results/figures/ex1_*.png,
%          results/tables/ex1_*.csv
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
prm.estEnd         = datetime(2019, 12, 30);   % last day of the Estimation Period (exam)
prm.periodsPerYear = 252;                      % annualisation of means and covariances (exam)
prm.rfAnnual       = 0;                        % risk-free rate (exam)
prm.nFrontier      = 100;                      % points of each efficient frontier
prm.maxWeight1a    = 0.30;                     % 1a: single-asset cap
prm.maxWeight1b    = 0.225;                    % 1b: single-asset cap of the mandate
% 1b group limits, written as A*w <= b on the rows of G (Equity, Gov, Credit, Real):
% Equity >= 35%, Equity <= 60%, Gov >= 15%, Credit <= 30%, Real >= 10%, Real <= 25%
prm.groupRows1b    = [1; 1; 2; 3; 4; 4];
prm.groupSign1b    = [-1; 1; -1; 1; -1; 1];
prm.groupBound1b   = [-0.35; 0.60; -0.15; 0.30; -0.10; 0.25];
prm.nResamples     = 100;                      % 1c: bootstrap samples (exam)
prm.seed           = 2026;                     % 1c: rng(2026, 'twister') (exam)
prm.groupLabels    = {'Equity', 'Government Bonds', 'Credit', 'Real Assets'};

fprintf('==================== EXERCISE 1: MEAN-VARIANCE ====================\n');

%% 1. DATA ------------------------------------------------------------------
% Daily simple returns on the full series, each assigned to its ending date,
% then split into the Estimation (2010-2019) and Evaluation (2020-2023) periods.
[dates, prices, assetNames] = loadPrices(fullfile(dataDir, 'Exam_Asset_Prices.xlsx'), 'Sheet1');
[ret, retDates] = simpleReturns(prices, dates);
N = size(ret, 2);
isEst  = retDates <= prm.estEnd;
isEva  = retDates >  prm.estEnd;
retEst = ret(isEst, :);                        % used for mu, Sigma and the weights
retEva = ret(isEva, :);                        % used only for realised performance
T_est  = size(retEst, 1);
G = groupMatrix(fullfile(dataDir, 'Exam_Asset_Mapping.xlsx'), assetNames, prm.groupLabels);

mu       = mean(retEst, 1)' * prm.periodsPerYear;
Sigma    = cov(retEst) * prm.periodsPerYear;
Sigma    = (Sigma + Sigma') / 2;
assetVol = sqrt(diag(Sigma));
corrMat  = corrcoef(retEst, 'Rows', 'pairwise');
corrEva  = corrcoef(retEva);

fprintf('Estimation Period: %s - %s (%d returns); Evaluation Period: %s - %s\n', ...
    char(min(retDates(isEst)), 'dd-MMM-yyyy'), char(max(retDates(isEst)), 'dd-MMM-yyyy'), T_est, ...
    char(min(retDates(isEva)), 'dd-MMM-yyyy'), char(max(retDates(isEva)), 'dd-MMM-yyyy'));
assetTab = table(assetNames(:), 100*mu, 100*assetVol, mu ./ assetVol, ...
    'VariableNames', {'Asset', 'MeanPct', 'VolPct', 'StandAloneSharpe'});
disp(assetTab);

%% 2. 1a - CLASSICAL OPPORTUNITY SET ----------------------------------------
% Fully invested and long-only (default constraints), 0 <= w_i <= 30%.
p_1a  = Portfolio('AssetList', assetNames, 'RiskFreeRate', prm.rfAnnual);
p_1a  = setAssetMoments(p_1a, mu, Sigma);
p_1a  = setDefaultConstraints(p_1a);
pc_1a = setBounds(p_1a, zeros(N,1), prm.maxWeight1a*ones(N,1));

WFront_1a = estimateFrontier(pc_1a, prm.nFrontier);
[volFront_1a, retFront_1a] = estimatePortMoments(pc_1a, WFront_1a);
wGMV_1a = estimateFrontierLimits(pc_1a, 'min');
wMS_1a  = estimateMaxSharpeRatio(pc_1a);
[volGMV_1a, retGMV_1a] = estimatePortMoments(pc_1a, wGMV_1a);
[volMS_1a,  retMS_1a]  = estimatePortMoments(pc_1a, wMS_1a);

%% 3. 1b - MULTI-ASSET MANDATE ----------------------------------------------
% Group limits as A*w <= b; single-asset cap 22.5%.
p_1b  = Portfolio('AssetList', assetNames, 'RiskFreeRate', prm.rfAnnual);
p_1b  = setAssetMoments(p_1b, mu, Sigma);
p_1b  = setDefaultConstraints(p_1b);
pc_1b = setBounds(p_1b, zeros(N,1), prm.maxWeight1b*ones(N,1));
A_1b  = prm.groupSign1b .* G(prm.groupRows1b, :);
pc_1b = setInequality(pc_1b, A_1b, prm.groupBound1b);

WFront_1b = estimateFrontier(pc_1b, prm.nFrontier);
[volFront_1b, retFront_1b] = estimatePortMoments(pc_1b, WFront_1b);
wGMV_1b = estimateFrontierLimits(pc_1b, 'min');
wMS_1b  = estimateMaxSharpeRatio(pc_1b);
[volGMV_1b, retGMV_1b] = estimatePortMoments(pc_1b, wGMV_1b);
[volMS_1b,  retMS_1b]  = estimatePortMoments(pc_1b, wMS_1b);

%% 4. 1c - BOOTSTRAP-RESAMPLED ALLOCATION -----------------------------------
% Whole days are resampled, so the cross-asset dependence of each day is kept.
rng(prm.seed, 'twister');
[wResampled, Wbootstrap] = resampledMaxSharpe(pc_1b, retEst, prm.nResamples, prm.periodsPerYear);
bootstrapWeightStd = std(Wbootstrap, 0, 2);
ResamplingDiagnostics = table(assetNames(:), 100*wResampled, 100*bootstrapWeightStd, ...
    'VariableNames', {'Asset', 'AverageWeightPct', 'BootstrapWeightStdPct'});
disp(ResamplingDiagnostics);

% L1 distance from the classical solution: how much the allocation changes (not a turnover)
deltaResampled = sum(abs(wResampled - wMS_1b));
fprintf('L1 distance from 1b Max Sharpe: %.2f (L1 weight change)\n', deltaResampled);

%% 5. WEIGHTS, DIAGNOSTICS AND EVALUATION-PERIOD PERFORMANCE ----------------
labels = {'GMV_1a', 'MaxSharpe_1a', 'MaxSharpe_1b', 'Resampled_1c'};
W   = [wGMV_1a, wMS_1a, wMS_1b, wResampled];
wEW = ones(N,1) / N;                           % reference only

WeightTable = addvars(array2table(100*W, 'VariableNames', labels), assetNames(:), ...
    'Before', 1, 'NewVariableNames', 'Asset');
WeightTable.BootstrapStdPct = 100*bootstrapWeightStd;
disp(WeightTable);
disp(array2table(round(corrMat, 2), 'VariableNames', assetNames, 'RowNames', assetNames));

Diagnostics = portfolioDiagnostics(labels, W, mu, Sigma, G);
disp(Diagnostics);

% weights held fixed over the Evaluation Period; AnnReturn = CAGR
Perf = performanceTable(retEva, [W, wEW], [labels, {'EqualWeight'}], prm.periodsPerYear, prm.rfAnnual);
disp(Perf);
% realised performance of each single asset (100% in one asset)
PerfAssets = performanceTable(retEva, eye(N), assetNames, prm.periodsPerYear, prm.rfAnnual);
disp(PerfAssets);

writetable(assetTab,    fullfile(tabDir, 'ex1_assets.csv'));
writetable(WeightTable, fullfile(tabDir, 'ex1_weights.csv'));
writetable(Diagnostics, fullfile(tabDir, 'ex1_diagnostics.csv'));
writetable(Perf, fullfile(tabDir, 'ex1_performance.csv'), 'WriteRowNames', true);

%% 6. FIGURES AND FIGURE DATA ------------------------------------------------
% The figures of the report are drawn from these tables (report_src/figs.py).
writetable(table(100*volFront_1a, 100*retFront_1a, 'VariableNames', {'Vol', 'Ret'}), ...
    fullfile(tabDir, 'ex1_frontier_1a.csv'));
writetable(table(100*volFront_1b, 100*retFront_1b, 'VariableNames', {'Vol', 'Ret'}), ...
    fullfile(tabDir, 'ex1_frontier_1b.csv'));
writetable(table({'GMV_1a'; 'MS_1a'; 'GMV_1b'; 'MS_1b'}, 100*[volGMV_1a; volMS_1a; volGMV_1b; volMS_1b], ...
    100*[retGMV_1a; retMS_1a; retGMV_1b; retMS_1b], 'VariableNames', {'Point', 'Vol', 'Ret'}), ...
    fullfile(tabDir, 'ex1_frontier_points.csv'));
writetable(array2table(corrMat, 'VariableNames', assetNames), fullfile(tabDir, 'ex1_corr_est.csv'));
writetable(array2table(corrEva, 'VariableNames', assetNames), fullfile(tabDir, 'ex1_corr_eva.csv'));

col1a = [0 0.45 0.74];
col1b = [0.85 0.33 0.10];
fig = figure('Units', 'centimeters', 'Position', [2 2 16 9]);
hold on; grid on; box on;
plot(100*volFront_1a, 100*retFront_1a, 'LineWidth', 1.8, 'Color', col1a);
plot(100*volFront_1b, 100*retFront_1b, 'LineWidth', 1.8, 'Color', col1b);
scatter(100*volGMV_1a, 100*retGMV_1a, 45, col1a, 'filled', 'o');
scatter(100*volMS_1a,  100*retMS_1a,  55, col1a, 'filled', 'd');
scatter(100*volGMV_1b, 100*retGMV_1b, 45, col1b, 'filled', 'o');
scatter(100*volMS_1b,  100*retMS_1b,  55, col1b, 'filled', 'd');
plot([0 100*volMS_1a], [0 100*retMS_1a], ':', 'Color', col1a);     % tangency lines from rf = 0
plot([0 100*volMS_1b], [0 100*retMS_1b], ':', 'Color', col1b);
xlim([0 15]); ylim([0 13]);
xlabel('Annualized volatility (%)');
ylabel('Expected annual return (%)');
legend({'Frontier 1a', 'Frontier 1b', 'GMV 1a', 'Max Sharpe 1a', 'GMV 1b', 'Max Sharpe 1b', ...
    'Tangency 1a (r_f = 0)', 'Tangency 1b (r_f = 0)'}, 'Location', 'southeast', 'FontSize', 8);
saveFigure(fig, figDir, 'ex1_frontiers');

fig = figure('Units', 'centimeters', 'Position', [2 2 18 8]);
tiledlayout(1, 2, 'TileSpacing', 'compact');
nexttile; imagesc(corrMat); clim([-1 1]); axis square; title('Estimation 2010-2019');
set(gca, 'XTick', 1:N, 'XTickLabel', assetNames, 'YTick', 1:N, 'YTickLabel', assetNames, ...
    'TickLabelInterpreter', 'none', 'FontSize', 7); xtickangle(45);
nexttile; imagesc(corrEva); clim([-1 1]); axis square; title('Evaluation 2020-2023');
set(gca, 'XTick', 1:N, 'XTickLabel', assetNames, 'YTick', 1:N, 'YTickLabel', [], ...
    'TickLabelInterpreter', 'none', 'FontSize', 7); xtickangle(45);
colorbar;
saveFigure(fig, figDir, 'ex1_correlations');

%% 7. SUPPORTING STATISTICS QUOTED IN THE REPORT -----------------------------
fprintf('\n---------- Supporting statistics quoted in the report ----------\n');
fprintf('1a frontier: GMV vol %.2f%%, highest return %.2f%% | 1b frontier: GMV vol %.2f%%, highest return %.2f%%\n', ...
    100*volGMV_1a, 100*max(retFront_1a), 100*volGMV_1b, 100*max(retFront_1b));
% Sec. 1.4 and 3.4: calendar-year 2022 returns and the change in volatilities and correlations
is2022 = year(retDates) == 2022;
disp(array2table(100*[prod(1 + ret(is2022,:), 1) - 1; assetVol'; std(retEva)*sqrt(prm.periodsPerYear)], ...
    'VariableNames', assetNames, 'RowNames', {'Return2022Pct', 'VolEstPct', 'VolEvaPct'}));
iFI  = logical(G(2,:) + G(3,:));
iEq  = logical(G(1,:));
iAll = true(1, N);
pairs = {'all pairs', iAll, iAll; 'within fixed income', iFI, iFI; ...
         'fixed income - equity', iFI, iEq; 'within equity', iEq, iEq};
for k = 1:size(pairs, 1)
    fprintf('Average correlation, %s: %.2f (2010-2019) -> %.2f (2020-2023)\n', pairs{k,1}, ...
        averageCorrelation(corrMat, pairs{k,2}, pairs{k,3}), averageCorrelation(corrEva, pairs{k,2}, pairs{k,3}));
end
named = {'Credit_A', 'Credit_B'; 'GovBond_A', 'Equity_A'; 'Credit_A', 'Equity_A'};
for k = 1:size(named, 1)
    a = strcmp(assetNames, named{k,1});  b = strcmp(assetNames, named{k,2});
    fprintf('Correlation %s - %s: %.2f -> %.2f\n', named{k,1}, named{k,2}, corrMat(a,b), corrEva(a,b));
end
iGB = strcmp(assetNames, 'GovBond_B');
fprintf('1c: L1 distance %.1f%%, of which GovBond_B %.1f%%\n', 100*deltaResampled, ...
    100*abs(wResampled(iGB) - wMS_1b(iGB)));

%% 8. SAVE -------------------------------------------------------------------
ex1.prm         = prm;
ex1.dataDir     = dataDir;
ex1.assetNames  = assetNames;
ex1.ret         = ret;
ex1.retDates    = retDates;
ex1.isEst       = isEst;
ex1.isEva       = isEva;
ex1.T_est       = T_est;
ex1.G           = G;
ex1.mu          = mu;
ex1.Sigma       = Sigma;
ex1.assetVol    = assetVol;
ex1.corrMat     = corrMat;
ex1.corrEva     = corrEva;
ex1.labels      = labels;
ex1.W           = W;                           % [GMV 1a, MS 1a, MS 1b, Resampled 1c]
ex1.Wbootstrap  = Wbootstrap;
ex1.frontier1a  = [volFront_1a, retFront_1a];
ex1.frontier1b  = [volFront_1b, retFront_1b];
ex1.diagnostics = Diagnostics;
ex1.perf        = Perf;
save(fullfile(resDir, 'ex1_meanvariance.mat'), 'ex1');
fprintf('Saved results/ex1_meanvariance.mat\n');
