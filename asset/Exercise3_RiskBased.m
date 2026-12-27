%% =========================================================================
%  EXERCISE 3 - DIVERSIFICATION UNDER CORRELATION STRESS
%  Computational Finance 2026-2027 - Asset management exam, Group 03, Version A
%
%  QUESTIONS (exam text)
%    3a  With the Estimation-Period covariance and the mandate (fully
%        invested, long-only, w_i <= 25%, Equity >= 30%, Government Bonds +
%        Real Assets >= 25%) compare GMV (E3_GMV), Most Diversified Portfolio
%        (E3_MDP) and constrained ERC (E3_ERC, minimum deviation from equal
%        relative risk contributions): weights, risk contributions,
%        diversification characteristics.
%    3b  Freeze the 3a weights and apply C_stress = (1-alpha) C + alpha 11',
%        alpha = 0.50, preserving the asset volatilities: stressed volatility,
%        Diversification Ratio and relative risk contributions; which metrics
%        do not change with frozen weights and which respond.
%    3c  Re-optimise GMV (E3_GMV_STRESS) and ERC (E3_ERC_STRESS) under the
%        stressed covariance and the same mandate; compare weights,
%        diversification metrics and risk contributions; which allocation is
%        more robust, and by which measure.
%  ANSWERS (developed below and in Sec. 3 of the report)
%    3a  The equity floor binds in all three; each portfolio is best on the
%        measure it optimises (GMV vol 4.09%, MDP DR 2.23, ERC RBE 0.029).
%    3b  Capital metrics are unchanged; volatility rises by 62-73% and the DR
%        falls to about 1.28 for all three portfolios.
%    3c  The GMV reallocates 30% of capital for a 0.3-point volatility gain,
%        the ERC adjusts only within fixed income: the ERC is more robust in
%        weight stability and risk balance, the GMV only in volatility.
%  The script also writes the STATIC_WEIGHTS sheet of Exercises 1-3.
%
%  INPUT : results/ex1_meanvariance.mat, results/ex2_blacklitterman.mat,
%          data/Weights_Template_Version_A.xlsx
%  OUTPUT: results/ex3_riskbased.mat, results/tables/ex3_*.csv,
%          results/Group03_Weights.xlsx (STATIC_WEIGHTS, INFO Group_ID)
%  =========================================================================

%% 0. SETUP ----------------------------------------------------------------
clearvars; close all; clc;

rootDir = fileparts(mfilename('fullpath'));
if isempty(rootDir)
    rootDir = pwd;
end
addpath(fullfile(rootDir, 'functions'));
[resDir, ~, tabDir] = projectFolders(rootDir);

s1file = fullfile(resDir, 'ex1_meanvariance.mat');
s2file = fullfile(resDir, 'ex2_blacklitterman.mat');
if ~exist(s1file, 'file') || ~exist(s2file, 'file')
    error('Exercise3:missingInputs', 'Run Exercise1_MeanVariance.m and Exercise2_BlackLitterman.m first.');
end
load(s1file, 'ex1');
load(s2file, 'ex2');

% ---------------- Parameters ---------------------------------------------
prm.maxWeight      = 0.25;                     % mandate: single-asset cap
prm.minEquity      = 0.30;                     % mandate: Equity >= 30%
prm.minGovReal     = 0.25;                     % mandate: Government Bonds + Real Assets >= 25%
prm.alpha          = 0.50;                     % 3b: stress intensity (exam)
prm.periodsPerYear = ex1.prm.periodsPerYear;
prm.rfAnnual       = ex1.prm.rfAnnual;
prm.groupID        = "Group03";
% fmincon for the ERC (sqp, tight tolerances: the objective is of order 1e-2)
prm.options = optimoptions('fmincon', 'Display', 'off', 'Algorithm', 'sqp', ...
    'ConstraintTolerance', 1e-10, 'OptimalityTolerance', 1e-10, ...
    'StepTolerance', 1e-12, 'MaxIterations', 2000);

assetNames = ex1.assetNames;
N        = numel(assetNames);
Sigma    = ex1.Sigma;
assetVol = ex1.assetVol;
corrMat  = ex1.corrMat;
G        = ex1.G;
retEva   = ex1.ret(ex1.isEva, :);

fprintf('==================== EXERCISE 3: RISK-BASED ALLOCATION ====================\n');

%% 1. 3a - THREE RISK-BASED ALLOCATIONS -------------------------------------
% Mandate as A*w <= b: -Equity <= -30%, -(Gov + Real) <= -25%.
lb = zeros(N,1);
ub = prm.maxWeight * ones(N,1);
A  = [-G(1,:); -(G(2,:) + G(4,:))];
b  = [-prm.minEquity; -prm.minGovReal];

% MDP: with the asset volatilities as expected returns and rf = 0 the Sharpe
% ratio maximised by estimateMaxSharpeRatio is w'sigma / sqrt(w'Sigma w), the DR.
% The GMV does not depend on the expected returns.
p_3a = Portfolio('AssetList', assetNames, 'RiskFreeRate', prm.rfAnnual);
p_3a = setAssetMoments(p_3a, assetVol, Sigma);
p_3a = setDefaultConstraints(p_3a);
p_3a = setBounds(p_3a, lb, ub);
p_3a = setInequality(p_3a, A, b);
wGMV_3a = estimateFrontierLimits(p_3a, 'min');
wMDP_3a = estimateMaxSharpeRatio(p_3a);

% ERC: non-convex under the mandate -> multi-start (EW, GMV, MDP, inverse vol)
starts = [ones(N,1)/N, wGMV_3a, wMDP_3a, (1./assetVol)/sum(1./assetVol)];
[wERC_3a, ~, vals, flags] = ercWeights(Sigma, starts, A, b, lb, ub, prm.options);
fprintf('ERC start %d: objective %.6f (flag %d)\n', [(1:numel(vals)); vals'; flags']);
if isempty(wERC_3a)
    error('Exercise3:ercNoConvergence', 'Constrained ERC did not converge from any start.');
end

labels_3a = {'GMV'; 'MDP'; 'ERC'};
W_3a = [wGMV_3a, wMDP_3a, wERC_3a];
RRC_3a = riskContributions(W_3a, Sigma);
Metrics_3a = portfolioDiagnostics(labels_3a, W_3a, [], Sigma, G);
disp(array2table(100*W_3a, 'RowNames', assetNames(:), 'VariableNames', {'GMVPct', 'MDPPct', 'ERCPct'}));
disp(Metrics_3a);
disp(array2table(100*RRC_3a, 'RowNames', assetNames(:), 'VariableNames', {'GMV', 'MDP', 'ERC'}));
% marginal contribution to risk: MRC_i = (Sigma w)_i / sigma_P
MRC_3a = (Sigma * W_3a) ./ sqrt(sum(W_3a .* (Sigma*W_3a), 1));
disp(array2table(100*MRC_3a, 'RowNames', assetNames(:), 'VariableNames', {'GMV', 'MDP', 'ERC'}));

%% 2. 3b - CORRELATION STRESS WITH FROZEN WEIGHTS ----------------------------
[SigmaStress, CorrStress] = correlationStress(corrMat, assetVol, prm.alpha);
Metrics_3b = portfolioDiagnostics(labels_3a, W_3a, [], SigmaStress, G);
RRC_3b = riskContributions(W_3a, SigmaStress);
if any(Metrics_3b.VolPct < Metrics_3a.VolPct - 1e-6)
    warning('Exercise3:volFell', 'A long-only portfolio volatility unexpectedly fell under the stress.');
end
if any(Metrics_3b.DR > Metrics_3a.DR + 1e-8)
    warning('Exercise3:drRose', 'Diversification Ratio unexpectedly increased under the stress.');
end

% (1) what responds to the stress: volatility, DR, risk-contribution balance
eqRRC_3a = 100 * (G(1,:) * RRC_3a)';
eqRRC_3b = 100 * (G(1,:) * RRC_3b)';
RiskComparison_3b = table(labels_3a, Metrics_3a.VolPct, Metrics_3b.VolPct, Metrics_3b.VolPct - Metrics_3a.VolPct, ...
    Metrics_3a.DR, Metrics_3b.DR, Metrics_3a.RBE, Metrics_3b.RBE, eqRRC_3a, eqRRC_3b, ...
    'VariableNames', {'Portfolio', 'VolBasePct', 'VolStressPct', 'VolChangePp', ...
    'DRBase', 'DRStress', 'RBEBase', 'RBEStress', 'EquityRRCBasePct', 'EquityRRCStressPct'});
disp(RiskComparison_3b);
% (2) relative risk contributions, original vs stressed (same frozen weights)
RRCcompare_3b = array2table(100*[RRC_3a(:,1) RRC_3b(:,1) RRC_3a(:,2) RRC_3b(:,2) RRC_3a(:,3) RRC_3b(:,3)], ...
    'RowNames', assetNames(:), ...
    'VariableNames', {'GMV_base', 'GMV_stress', 'MDP_base', 'MDP_stress', 'ERC_base', 'ERC_stress'});
disp(RRCcompare_3b);
% (3) metrics that cannot change with frozen weights and unchanged asset volatilities
disp(table(labels_3a, Metrics_3a.HHI, Metrics_3a.EffN, Metrics_3a.MaxWeightPct, 100*(assetVol'*W_3a)', ...
    'VariableNames', {'Portfolio', 'HHI', 'Neff', 'MaxWeightPct', 'WeightedAvgVolPct'}));
offDiag = ~eye(N);
fprintf('Average off-diagonal correlation: %.3f -> %.3f\n', mean(corrMat(offDiag)), mean(CorrStress(offDiag)));

%% 3. 3c - RE-OPTIMISATION UNDER STRESS --------------------------------------
p_3c = setAssetMoments(p_3a, assetVol, SigmaStress);
wGMV_3c = estimateFrontierLimits(p_3c, 'min');
starts_3c = [ones(N,1)/N, wGMV_3c, wERC_3a, (1./assetVol)/sum(1./assetVol)];   % EW, GMV, ERC, inverse vol
[wERC_3c, ~, vals, flags] = ercWeights(SigmaStress, starts_3c, A, b, lb, ub, prm.options);
fprintf('Stressed ERC start %d: objective %.6f (flag %d)\n', [(1:numel(vals)); vals'; flags']);
if isempty(wERC_3c)
    error('Exercise3:ercNoConvergence', 'Constrained ERC did not converge from any start.');
end

labels_3c = {'GMV'; 'ERC'};
W_3c = [wGMV_3c, wERC_3c];
W_frozen = W_3a(:, [1 3]);
Metrics_3c = portfolioDiagnostics(labels_3c, W_3c, [], SigmaStress, G);
RRC_3c = riskContributions(W_3c, SigmaStress);
L1_3c = sum(abs(W_3c - W_frozen), 1)';
if Metrics_3c.VolPct(1) > Metrics_3b.VolPct(1) + 1e-6
    warning('Exercise3:gmvWorse', 'Re-optimised GMV has higher volatility than the frozen GMV.');
end

Weights_3c = array2table(100*[W_frozen(:,1) W_3c(:,1) W_frozen(:,2) W_3c(:,2)], 'RowNames', assetNames(:), ...
    'VariableNames', {'GMV_base', 'GMV_reopt', 'ERC_base', 'ERC_reopt'});
disp(Weights_3c);
RRCcompare_3c = array2table(100*[RRC_3b(:,1) RRC_3c(:,1) RRC_3b(:,2) RRC_3b(:,3) RRC_3c(:,2)], ...
    'RowNames', assetNames(:), ...
    'VariableNames', {'GMV_frozen', 'GMV_reopt', 'MDP_frozen', 'ERC_frozen', 'ERC_reopt'});
disp(RRCcompare_3c);
RiskComparison_3c = table(labels_3c, Metrics_3b.VolPct([1 3]), Metrics_3c.VolPct, ...
    Metrics_3b.DR([1 3]), Metrics_3c.DR, Metrics_3b.RBE([1 3]), Metrics_3c.RBE, ...
    Metrics_3a.EffN([1 3]), Metrics_3c.EffN, eqRRC_3b([1 3]), 100*(G(1,:) * RRC_3c)', 100*L1_3c, ...
    'VariableNames', {'Portfolio', 'VolFrozenPct', 'VolReoptPct', 'DRFrozen', 'DRReopt', ...
    'RBEFrozen', 'RBEReopt', 'NeffFrozen', 'NeffReopt', 'EquityRRCFrozenPct', 'EquityRRCReoptPct', 'L1FromBasePct'});
disp(RiskComparison_3c);
disp(array2table([assetVol, corrMat(:,5), CorrStress(:,5)], 'RowNames', assetNames, ...
    'VariableNames', {'Vol', 'Corr_GovA_base', 'Corr_GovA_stress'}));

%% 4. EVALUATION-PERIOD PERFORMANCE -----------------------------------------
labels_perf = {'GMV', 'MDP', 'ERC', 'GMV_stress', 'ERC_stress'};
Perf_3 = performanceTable(retEva, [W_3a, W_3c], labels_perf, prm.periodsPerYear, prm.rfAnnual);
disp(Perf_3);

writetable(addvars(array2table(100*[W_3a, W_3c], 'VariableNames', labels_perf), assetNames(:), ...
    'Before', 1, 'NewVariableNames', 'Asset'), fullfile(tabDir, 'ex3_weights.csv'));
writetable(Metrics_3a,        fullfile(tabDir, 'ex3_diagnostics.csv'));
writetable(RiskComparison_3b, fullfile(tabDir, 'ex3_stress_frozen.csv'));
writetable(RRCcompare_3c, fullfile(tabDir, 'ex3_rrc_stress.csv'), 'WriteRowNames', true);
writetable(RiskComparison_3c, fullfile(tabDir, 'ex3_stress_reoptimised.csv'));
writetable(Perf_3, fullfile(tabDir, 'ex3_performance.csv'), 'WriteRowNames', true);

%% 5. SUPPORTING STATISTICS QUOTED IN THE REPORT -----------------------------
fprintf('\n---------- Supporting statistics quoted in the report ----------\n');
fprintf('3b: MDP (frozen) stressed risk contributions (%%): %s; equity %.2f%%\n', ...
    mat2str(round(100*RRC_3b(:,2)', 2)), eqRRC_3b(2));
fprintf('3c: capital reallocated GMV %.1f%%, ERC %.1f%%\n', 50*L1_3c(1), 50*L1_3c(2));

%% 6. EXPORT: STATIC_WEIGHTS OF EXERCISES 1-3 --------------------------------
% Portfolio_IDs as in the template (not renamed) and the matching weights.
portfolioIDs = {'E1_GMV_BASE', 'E1_MAXSHARPE_BASE', 'E1_MAXSHARPE_MANDATE', 'E1_MAXSHARPE_RESAMPLED', ...
                'E2_BL_BASE', 'E2_BL_HIGHCONF', ...
                'E3_GMV', 'E3_MDP', 'E3_ERC', 'E3_GMV_STRESS', 'E3_ERC_STRESS'};
W_export = [ex1.W, ex2.wBase, ex2.wHigh, wGMV_3a, wMDP_3a, wERC_3a, wGMV_3c, wERC_3c];
outFile = fullfile(resDir, 'Group03_Weights.xlsx');
nRows = writeStaticWeights(fullfile(ex1.dataDir, 'Weights_Template_Version_A.xlsx'), outFile, ...
    prm.groupID, portfolioIDs, assetNames, W_export);
fprintf('Weights written to %s (%d rows)\n', outFile, nRows);

%% 7. SAVE -------------------------------------------------------------------
ex3.prm          = rmfield(prm, 'options');
ex3.W_3a         = W_3a;                       % [GMV, MDP, ERC]
ex3.W_3c         = W_3c;                       % [GMV stress, ERC stress]
ex3.RRC_3a       = RRC_3a;
ex3.RRC_3b       = RRC_3b;
ex3.RRC_3c       = RRC_3c;
ex3.SigmaStress  = SigmaStress;
ex3.metrics_3a   = Metrics_3a;
ex3.metrics_3b   = Metrics_3b;
ex3.metrics_3c   = Metrics_3c;
ex3.perf         = Perf_3;
ex3.portfolioIDs = portfolioIDs;
ex3.W_export     = W_export;
save(fullfile(resDir, 'ex3_riskbased.mat'), 'ex3');
fprintf('Saved results/ex3_riskbased.mat\n');
