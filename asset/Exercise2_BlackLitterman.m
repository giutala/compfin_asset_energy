%% =========================================================================
%  EXERCISE 2 - BLACK-LITTERMAN PORTFOLIO CONSTRUCTION
%  Computational Finance 2026-2027 - Asset management exam, Group 03, Version A
%
%  QUESTIONS (exam text)
%    2a  Equilibrium prior from BL_Reference_Weights_A.xlsx, MRP = 5%,
%        rf = 0, tau = 1/T (T daily returns of the Estimation Period). Views:
%        (1) RealAsset_A excess return 4.5%; (2) Equity_C outperforms
%        Equity_B by 1.0 point; (3) Credit_A outperforms Credit_B by 0.75
%        points. Omega_kk = c_k tau p_k Sigma p_k', c = [1, 1, 1]. Maximum
%        Sharpe BL portfolio (E2_BL_BASE) on the posterior mean and the
%        posterior predictive covariance: fully invested, long-only,
%        w_i <= 25%, Equity 35-65%.
%    2b  Higher confidence in View 3 only (c_3 = 0.25): posterior returns,
%        Maximum Sharpe allocation (E2_BL_HIGHCONF), posterior values of the
%        three view portfolios and active weights.
%    2c  Compare the reference, the classical constrained Maximum Sharpe of
%        Exercise 1 and the two BL portfolios: which differences come from
%        expected-return estimation, from the views and from the constraints.
%  ANSWERS (developed below and in Sec. 2 of the report)
%    2a  lambda = 10.83; View 3 drives the allocation: Credit_B to zero,
%        GovBond_A to the 25% cap, equity down to 36.4%.
%    2b  The posterior of View 3 rises from -0.49% to 0.25%, but only three
%        weights move: the constraints absorb most of the effect.
%    2c  Expected-return estimation sets the shape of the allocation, the
%        views the targeted deviations, the constraints how far both go.
%
%  INPUT : results/ex1_meanvariance.mat, data/BL_Reference_Weights_A.xlsx
%  OUTPUT: results/ex2_blacklitterman.mat, results/tables/ex2_*.csv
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
if ~exist(s1file, 'file')
    error('Exercise2:missingExercise1', 'Run Exercise1_MeanVariance.m first (%s not found).', s1file);
end
load(s1file, 'ex1');

% ---------------- Parameters ---------------------------------------------
prm.marketRiskPremium = 0.05;                  % annual market risk premium (exam)
prm.rfAnnual          = ex1.prm.rfAnnual;
prm.periodsPerYear    = ex1.prm.periodsPerYear;
prm.tau               = 1 / ex1.T_est;         % tau = 1/T (exam)
prm.cBase             = [1; 1; 1];             % 2a: view confidence (exam)
prm.cHigh             = [1; 1; 0.25];          % 2b: higher confidence in View 3 only (exam)
prm.maxWeight         = 0.25;                  % BL mandate: single-asset cap
prm.equityBounds      = [0.35; 0.65];          % BL mandate: Equity between 35% and 65%
% views: (1) RealAsset_A = 4.5%; (2) Equity_C - Equity_B = 1%; (3) Credit_A - Credit_B = 0.75%
prm.viewLong  = {'RealAsset_A', 'Equity_C', 'Credit_A'};
prm.viewShort = {'',            'Equity_B', 'Credit_B'};
prm.Q         = [0.045; 0.01; 0.0075];

assetNames = ex1.assetNames;
N        = numel(assetNames);
Sigma    = ex1.Sigma;
mu       = ex1.mu;
G        = ex1.G;
retEva   = ex1.ret(ex1.isEva, :);
tau      = prm.tau;
wMS_1a   = ex1.W(:, 2);
wMS_1b   = ex1.W(:, 3);

fprintf('==================== EXERCISE 2: BLACK-LITTERMAN ====================\n');

%% 1. 2a - EQUILIBRIUM PRIOR ------------------------------------------------
refTbl = readtable(fullfile(ex1.dataDir, 'BL_Reference_Weights_A.xlsx'));   % Asset, ReferenceWeight
[found, loc] = ismember(assetNames, refTbl.Asset);
if ~all(found)
    error('Exercise2:referenceWeights', 'Reference weights are missing for some assets.');
end
wRef = refTbl.ReferenceWeight(loc);            % same order as assetNames
[piEq, lambda] = impliedReturns(Sigma, wRef, prm.marketRiskPremium);

%% 2. 2a - VIEWS AND POSTERIOR -----------------------------------------------
K = numel(prm.Q);
P = zeros(K, N);
for k = 1:K
    P(k, strcmp(assetNames, prm.viewLong{k})) = 1;
    if ~isempty(prm.viewShort{k})
        P(k, strcmp(assetNames, prm.viewShort{k})) = -1;
    end
end
Q = prm.Q;
viewNames = {'RealAsset_A excess return'; 'Equity_C minus Equity_B'; 'Credit_A minus Credit_B'};
disp(table(viewNames, Q*100, P*piEq*100, 'VariableNames', {'View', 'Q_Pct', 'PriorViewValuePct'}));

% Omega_kk = c_k tau p_k Sigma p_k': a view on a more volatile portfolio is less precise
viewVariance = diag(P * Sigma * P');
Omega_2a = tau * diag(prm.cBase .* viewVariance);
[muBL_2a, SigmaBL_2a] = blPosterior(piEq, Sigma, P, Q, Omega_2a, tau);

disp(table(assetNames(:), 100*piEq, 100*muBL_2a, 10000*(muBL_2a - piEq), ...
    'VariableNames', {'Asset', 'PriorPct', 'BLPct', 'ShiftBps'}));
disp(table(viewNames, 100*(P*piEq), 100*Q, 100*(P*muBL_2a), diag(Omega_2a), ...
    'VariableNames', {'View', 'PriorPct', 'TargetPct', 'PosteriorPct', 'ViewVariance'}));

%% 3. 2a - BASELINE BL PORTFOLIO --------------------------------------------
p_2a   = Portfolio('AssetList', assetNames, 'RiskFreeRate', prm.rfAnnual);
p_2a   = setAssetMoments(p_2a, muBL_2a, SigmaBL_2a);
p_2a   = setDefaultConstraints(p_2a);
pBL_2a = setBounds(p_2a, zeros(N,1), prm.maxWeight*ones(N,1));
pBL_2a = setInequality(pBL_2a, [-G(1,:); G(1,:)], [-prm.equityBounds(1); prm.equityBounds(2)]);
wMS_2a = estimateMaxSharpeRatio(pBL_2a);

blReturn_2a = wMS_2a' * muBL_2a;
blVol_2a    = sqrt(wMS_2a' * SigmaBL_2a * wMS_2a);
disp(table(assetNames(:), 100*wRef, 100*wMS_2a, 100*(wMS_2a - wRef), ...
    'VariableNames', {'Asset', 'ReferenceWeightPct', 'BLWeightPct', 'ActiveWeightPct'}));
fprintf('BL expected excess return: %.2f%%\n', 100*blReturn_2a);
fprintf('BL estimated volatility:   %.2f%%\n', 100*blVol_2a);
fprintf('BL estimated Sharpe:       %.3f\n', blReturn_2a / blVol_2a);
fprintf('BL equity exposure:        %.2f%%\n', 100*(G(1,:)*wMS_2a));

% Checks: posterior shifts with one view at a time (equities: rows 1-4) and the
% unconstrained BL optimum with View 3 only (about 46.5% Credit_A, -26.5% Credit_B)
for k = 1:K
    muK = blPosterior(piEq, Sigma, P(k,:), Q(k), tau * (prm.cBase(k) * (P(k,:)*Sigma*P(k,:)')), tau);
    fprintf('View %d alone, equity shifts (bps): %s\n', k, mat2str(round(10000*(muK(1:4) - piEq(1:4)))'));
end
[mu3, S3] = blPosterior(piEq, Sigma, P(3,:), Q(3), tau * (P(3,:)*Sigma*P(3,:)'), tau);
fprintf('Unconstrained BL weights with View 3 only (%%): %s\n', mat2str(round(100 * ((lambda*S3) \ mu3)', 2)));

%% 4. 2b - CONFIDENCE EXPERIMENT ---------------------------------------------
Omega_2b = tau * diag(prm.cHigh .* viewVariance);
[muBL_2b, SigmaBL_2b] = blPosterior(piEq, Sigma, P, Q, Omega_2b, tau);
disp(table(viewNames, 100*(P*piEq), 100*Q, 100*(P*muBL_2b), diag(Omega_2b), ...
    'VariableNames', {'View', 'PriorPct', 'TargetPct', 'PosteriorPct', 'ViewVariance'}));

pBL_2b = setAssetMoments(pBL_2a, muBL_2b, SigmaBL_2b);
wMS_2b = estimateMaxSharpeRatio(pBL_2b);
blReturn_2b = wMS_2b' * muBL_2b;
blVol_2b    = sqrt(wMS_2b' * SigmaBL_2b * wMS_2b);
disp(table(assetNames(:), 100*wRef, 100*wMS_2b, 100*(wMS_2b - wRef), ...
    'VariableNames', {'Asset', 'ReferenceWeightPct', 'BLWeightPct', 'ActiveWeightPct'}));
fprintf('BL expected excess return: %.2f%%\n', 100*blReturn_2b);
fprintf('BL estimated volatility:   %.2f%%\n', 100*blVol_2b);
fprintf('BL estimated Sharpe:       %.3f\n', blReturn_2b / blVol_2b);
fprintf('BL equity exposure:        %.2f%%\n\n', 100*(G(1,:)*wMS_2b));
disp(table(assetNames(:), 10000*(muBL_2b - muBL_2a), 'VariableNames', {'Asset', 'Change_2b_vs_2a_Bps'}));

%% 5. 2c - FRAMEWORK COMPARISON ---------------------------------------------
% Two bridge portfolios under the BL mandate change one ingredient at a time.
wMS_hist_2c = estimateMaxSharpeRatio(setAssetMoments(pBL_2a, mu, Sigma));     % historical moments
wMS_pi_2c   = estimateMaxSharpeRatio(setAssetMoments(pBL_2a, piEq, Sigma));   % prior, no views
% check: with the prior only, the optimiser gives back the reference portfolio
fprintf('Max |w_pi - w_ref| = %.2e\n', max(abs(wMS_pi_2c - wRef)));

labels_2c = {'Reference', 'MaxSharpe_1a', 'MaxSharpe_1b', 'MS_hist_BLmandate', ...
             'MS_pi_BLmandate', 'BL_base', 'BL_highconf'};
W_2c = [wRef, wMS_1a, wMS_1b, wMS_hist_2c, wMS_pi_2c, wMS_2a, wMS_2b];
WeightTable_2c = addvars(array2table(100*W_2c, 'VariableNames', labels_2c), assetNames(:), ...
    'Before', 1, 'NewVariableNames', 'Asset');
disp(WeightTable_2c);

ExpReturnCompare = table(assetNames(:), 100*mu, 100*piEq, 100*muBL_2a, 100*muBL_2b, ...
    'VariableNames', {'Asset', 'Historical_Pct', 'Prior_pi_Pct', 'BL_2a_Pct', 'BL_2b_Pct'});
disp(ExpReturnCompare);
ViewTable = table(viewNames, 100*Q, 100*(P*piEq), 100*(P*muBL_2a), 100*(P*muBL_2b), ...
    'VariableNames', {'View', 'TargetPct', 'PriorPct', 'PosteriorBasePct', 'PosteriorHighPct'});

%% 6. DIAGNOSTICS AND EVALUATION-PERIOD PERFORMANCE -------------------------
% Each portfolio with its own model: the ex-ante numbers are not comparable
% across frameworks, the weights, concentration and exposures are.
labels_new = {'Reference', 'BL_base', 'BL_highconf'};
W_new = [wRef, wMS_2a, wMS_2b];
Diagnostics_2c = [portfolioDiagnostics(labels_new(1), wRef,   piEq,    Sigma,      G); ...
                  portfolioDiagnostics(labels_new(2), wMS_2a, muBL_2a, SigmaBL_2a, G); ...
                  portfolioDiagnostics(labels_new(3), wMS_2b, muBL_2b, SigmaBL_2b, G)];
disp(Diagnostics_2c);
Perf_2c = performanceTable(retEva, W_new, labels_new, prm.periodsPerYear, prm.rfAnnual);
disp(Perf_2c);

writetable(ExpReturnCompare, fullfile(tabDir, 'ex2_expected_returns.csv'));
writetable(ViewTable,        fullfile(tabDir, 'ex2_views.csv'));
writetable(WeightTable_2c,   fullfile(tabDir, 'ex2_weights.csv'));
writetable(Diagnostics_2c,   fullfile(tabDir, 'ex2_diagnostics.csv'));
writetable(Perf_2c, fullfile(tabDir, 'ex2_performance.csv'), 'WriteRowNames', true);

%% 7. SUPPORTING STATISTICS QUOTED IN THE REPORT -----------------------------
fprintf('\n---------- Supporting statistics quoted in the report ----------\n');
fprintf('2a: lambda = %.2f\n', lambda);
corrRef = (Sigma*wRef) ./ (ex1.assetVol * sqrt(wRef'*Sigma*wRef));
disp(array2table(corrRef', 'VariableNames', assetNames, 'RowNames', {'CorrWithReference'}));
fprintf('2a: volatility of the View 3 portfolio %.2f%%\n', 100*sqrt(P(3,:)*Sigma*P(3,:)'));
for k = 2:3
    muK = blPosterior(piEq, Sigma, P(k,:), Q(k), tau * (prm.cBase(k) * (P(k,:)*Sigma*P(k,:)')), tau);
    fprintf('2a: View %d alone -> posterior Equity_C - Equity_B spread %.2f%%\n', k, 100*(P(2,:)*muK));
end
fprintf('2c: Neff of MS hist. (BL mandate) %.2f\n', 1/sum(wMS_hist_2c.^2));

%% 8. SAVE -------------------------------------------------------------------
ex2.prm         = prm;
ex2.wRef        = wRef;
ex2.lambda      = lambda;
ex2.piEq        = piEq;
ex2.P           = P;
ex2.Q           = Q;
ex2.muBL        = [muBL_2a, muBL_2b];
ex2.SigmaBL     = {SigmaBL_2a, SigmaBL_2b};
ex2.wBase       = wMS_2a;
ex2.wHigh       = wMS_2b;
ex2.wHist       = wMS_hist_2c;
ex2.wPi         = wMS_pi_2c;
ex2.diagnostics = Diagnostics_2c;
ex2.perf        = Perf_2c;
save(fullfile(resDir, 'ex2_blacklitterman.mat'), 'ex2');
fprintf('Saved results/ex2_blacklitterman.mat\n');
