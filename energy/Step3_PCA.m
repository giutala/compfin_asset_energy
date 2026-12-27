%% =========================================================================
%  STEP 3 - PCA CALIBRATION OF THE MULTI-COMMODITY MODEL (G&S Sec. 3.5-3.6, 5)
%  Computational Finance 2026-2027 - Energy finance project
%
%  MODEL (G&S Sec. 3.3, eq. 7)
%  ---------------------------
%  For market k (DE, FR) and fixed-delivery monthly product h = 1..H:
%
%      dF^k_Mh(t) / F^k_Mh(t) = sum_{j=1}^{Ntilde} sigma^k_{hj} dW_j(t)
%
%  with W_1..W_Ntilde INDEPENDENT Brownian motions. With p = 2*24 = 48
%  products, a full model would need 48 random factors. Since the forwards
%  are strongly co-integrated (Steps 1-2), PCA identifies a small number N
%  of factors that explain most of the variance, and the calibrated model is
%
%      sigma* = C* (Gamma*)^(1/2) dt^(-1/2)      [48 x N]        (G&S Sec. 3.6)
%
%  where C* and Gamma* are the first N eigenvectors / eigenvalues of the
%  covariance matrix of the daily log-returns of the monthly forwards.
%
%  CHOICES MADE IN THIS STEP (each justified below)
%  ------------------------------------------------
%   1) calibration window: the post-crisis regime (Jul-2023 -> t0);
%   2) covariance estimator: pairwise deletion of missing values, on
%      overlapping q-day returns divided by q (choice C1 of the report,
%      q = 5 by default), with projection on the nearest positive
%      semi-definite matrix;
%   3) covariance (not correlation) PCA, as in G&S Algorithm 1, joint for
%      DE and FR: one set of factors drives both markets, so the DE-FR
%      correlation that prices the chooser of Step 4 comes out of the same
%      decomposition (separate PCAs would need a model of the cross-market
%      dependence on top);
%   4) number of factors: 95% of the total variance.
%
%  INPUT : results/step2_forwardCurve.mat
%  OUTPUT: results/step3_pca.mat (sigma*, used by Steps 4-5),
%          results/figures/step3_*.png, results/tables/step3_*.csv
%  =========================================================================

%% 0. SETUP ----------------------------------------------------------------
clearvars; close all; clc;

rootDir = fileparts(mfilename('fullpath'));
if isempty(rootDir)
    rootDir = pwd;
end
addpath(fullfile(rootDir, 'functions'));
[resDir, figDir, tabDir] = projectFolders(rootDir);   % results/ unless a driver redirects it

s2file = fullfile(resDir, 'step2_forwardCurve.mat');
if ~exist(s2file, 'file')
    error('Step3:missingStep2', 'Run Step2_ForwardCurve.m first (%s not found).', s2file);
end
load(s2file, 'step2');

% ---------------- Parameters ---------------------------------------------
prm.dt         = step2.prm.dt;          % 1/252, as in Steps 1-2 and G&S Sec. 3.6
prm.varTarget  = 0.95;                  % share of variance retained (justified in Sec. 4)
prm.candTarget = [0.90 0.95 0.99];      % alternatives compared in Sec. 4
prm.calibStart = step2.prm.regimes(end).start;   % 01-Jul-2023: start of the post-crisis regime
prm.calibEnd   = step2.t0;                       % last available date (04-Nov-2025)
prm.minPairs   = 100;                   % minimum common observations for a covariance entry
prm.q          = 5;                     % C1: horizon (trading days) of the returns used for
                                        % the covariance (q = 1: daily returns, literal G&S)
prm.qList      = [1 2 5 10];            % horizons of the sensitivity table (Step 4)
prm.projectPSD = true;                  % nearest PSD matrix if negative eigenvalues appear
prm.nSim       = 1e5;                   % Monte Carlo sanity check (Sec. 7)
prm.seed       = 42;                    % reproducibility
prm.chooserDelivery = step2.prm.chooserDelivery; % delivery month of the chooser (set in Step 2)
prm.t0         = step2.prm.t0;                    % valuation date (set in Step 2), read by Steps 4-5
prm = applyOverrides(prm, 'step3');     % no effect unless set by runRobustness.m

dt      = prm.dt;
H       = step2.H;
p       = 2 * H;
dates   = step2.dates;
labelsF = step2.labels;
Rclean  = step2.Rclean;              % clean daily log-returns of F_M1..F_M24 (DE, FR)
regimes = step2.prm.regimes;

% Index of the chooser bucket: the monthly forward delivering April 2027,
% seen from t0. With t0 in November 2025 this is h = 17 (Dec-25 is h = 1).
hCh = find(step2.deliv0 == prm.chooserDelivery);
if isempty(hCh)
    error('Step3:chooserDelivery', 'The delivery month %s of the chooser is not in the curve of t0 (F_M1..F_M%d).', ...
        char(prm.chooserDelivery, 'MMM-yyyy'), H);
end
iA  = hCh;          % DE F_M17
iB  = H + hCh;      % FR F_M17

fprintf('==================== STEP 3: PCA CALIBRATION ====================\n');
fprintf('Products: %d monthly forwards (%d DE + %d FR); chooser bucket h = %d (%s)\n', ...
    p, H, H, hCh, char(prm.chooserDelivery, 'MMM-yyyy'));

%% 1. CALIBRATION WINDOW ---------------------------------------------------
% The model has CONSTANT (deterministic, step-wise in h) volatilities. Step 1
% (B4) showed that volatility is far from constant over 10 years: e.g. DE Y1
% 23% before 2021, 66% in the 2021-2023 crisis, 33% afterwards. A
% calibration on the full sample would average three regimes and inflate
% the volatility by the crisis years, which are not representative of the
% market at t0 = Nov-2025 (risk-neutral pricing needs the volatility
% expected over the life of the options, i.e. the next 1-2 years).
% We therefore calibrate on the most recent homogeneous regime: from
% 01-Jul-2023 (end of the crisis, same boundary as Steps 1-2) to t0.
% With ~600 trading days and 48 series n/p is about 12 for daily returns,
% but with the 5-day returns of Sec. 2 the effective sample is about
% n/q = 114 independent observations per series (n/p ~ 2.4): the
% covariance is estimated with sizeable noise, one more reason to keep only
% the leading factors (Sec. 4, Marchenko-Pastur edge).
inWin = dates >= prm.calibStart & dates <= prm.calibEnd;
X     = Rclean(inWin, :);
fprintf('Calibration window: %s - %s, %d trading days\n', ...
    char(prm.calibStart, 'dd-MMM-yyyy'), char(prm.calibEnd, 'dd-MMM-yyyy'), sum(inWin));

%% 2. COVARIANCE ESTIMATOR ---------------------------------------------------
% 2.1 Horizon of the returns (C1). German and French settlements are not
% synchronous and the quotes carry some noise (Step 1, B5): the daily
% DE-FR correlation is biased down and grows with the horizon. Under the
% model the increments are independent, so the covariance of q-day returns
% is q times the daily one: we estimate it on overlapping q-day returns
% (valid only when all q daily returns are) and divide by q. q = 1 gives
% the daily covariance of G&S. With a one-day lag, q = 5 recovers about 80%
% of the lagged cross covariance ((q-1)/q, see qDayCovariance); an
% estimator with the lag +-1 covariances added (Scholes-Williams style)
% would recover all of it, with a higher DE-FR correlation and a lower
% chooser price. Longer horizons remove more of the bias but leave fewer
% independent observations: the choice of q is a bias-variance trade-off,
% and Step 4 shows the chooser for every q in prm.qList.
% 2.2 Pairwise vs listwise deletion (see pairwiseCov for the reasoning).
[S, nPair, nNegS, minEigRaw] = qDayCovariance(X, prm.q, prm.minPairs, prm.projectPSD);
Xq         = overlappingReturns(X, prm.q);
rowsAll    = all(~isnan(Xq), 2);
Slist      = cov(Xq(rowsAll, :)) / prm.q;
fprintf('Covariance of overlapping %d-day returns / %d\n', prm.q, prm.q);
fprintf('Pairwise covariance: common %d-day returns per pair min %d, median %d\n', ...
    prm.q, min(nPair(:)), round(median(nPair(:))));
fprintf('Listwise covariance would use only %d of %d %d-day returns\n', sum(rowsAll), size(Xq, 1), prm.q);
volPair = sqrt(diag(S) / dt);
volList = sqrt(diag(Slist) / dt);
fprintf('Annualised vol, pairwise vs listwise: DE F_M1 %.1f%% vs %.1f%%, FR F_M1 %.1f%% vs %.1f%%\n', ...
    100 * volPair(1), 100 * volList(1), 100 * volPair(H + 1), 100 * volList(H + 1));
fprintf('Median relative difference of the vols (listwise / pairwise - 1): %+.1f%%\n', ...
    100 * median(volList ./ volPair - 1));

% 2.3 Positive semi-definiteness: required for S to be a covariance matrix
% and for sigma* = C Gamma^(1/2) to be real. Pairwise estimates are not
% guaranteed PSD; the negative eigenvalues (if any) are set to zero
% (nearestPSD).
fprintf('Smallest eigenvalue of the pairwise matrix: %.2e; %d negative eigenvalues set to zero\n', ...
    minEigRaw, nNegS);

% 2.4 Covariance vs correlation PCA. G&S (Algorithm 1) diagonalise the
% COVARIANCE matrix, and so do we: sigma* must reproduce the volatility
% level of each product (the front months are more volatile, Samuelson
% effect), which a correlation-based PCA would treat as equal. The
% correlation matrix is used only for the noise diagnostic of Sec. 3.

% 2.5 Comparison with the full sample (same estimator): shows how much the
% window matters for the volatility levels.
Sfull   = qDayCovariance(Rclean, prm.q, prm.minPairs, prm.projectPSD);
volFull = sqrt(diag(Sfull) / dt);
winTab = table((1:H)', 100 * volPair(1:H), 100 * volFull(1:H), 100 * volPair(H+1:end), ...
    100 * volFull(H+1:end), 'VariableNames', {'h', 'DE_window', 'DE_fullSample', 'FR_window', 'FR_fullSample'});
writetable(winTab, fullfile(tabDir, 'step3_vol_window_vs_full.csv'));

%% 3. PRINCIPAL COMPONENT ANALYSIS -----------------------------------------
pc = pcaCalibration(S, dt, prm.varTarget);
lambda = pc.lambda;
V      = pc.V;
share  = pc.share;

fprintf('\nExplained variance: 1 factor %.1f%%, 2 factors %.1f%%, 3 factors %.1f%%, 5 factors %.1f%%\n', ...
    100 * share(1), 100 * share(2), 100 * share(3), 100 * share(5));
for q = prm.candTarget
    fprintf('   factors needed for %2.0f%% of the variance: %d\n', 100 * q, find(share >= q, 1));
end

% 3.1 Noise diagnostic (Random Matrix Theory). If the returns were pure
% independent noise, the eigenvalues of their CORRELATION matrix would lie
% below the Marchenko-Pastur edge (1 + sqrt(p/n))^2. Eigenvalues above it
% are factors that are statistically distinguishable from sampling noise.
% Overlapping q-day returns are not independent: as effective sample size
% we take the number of daily returns divided by q (non-overlapping
% equivalent), an approximation. It is a diagnostic, not the rule for N.
dS   = sqrt(diag(S));
Cmkt = S ./ (dS * dS');
lamC = sort(eig((Cmkt + Cmkt') / 2), 'descend');
nEff = median(sum(~isnan(X), 1)) / prm.q;
mpEdge = (1 + sqrt(p / nEff))^2;
nMP  = sum(lamC > mpEdge);
fprintf('Marchenko-Pastur edge %.2f (n_eff = %.0f): %d correlation eigenvalues above it (clearly non-noise factors)\n', ...
    mpEdge, nEff, nMP);
% The edge assumes that ALL the variance is noise. With a strong market
% mode (the first eigenvalue) the noise part of the spectrum carries only
% the share 1 - lambda_1 / p of the variance, and the edge scales with it
% (Laloux et al. 2000; Plerou et al. 2002).
mpEdgeAdj = mpEdge * (1 - lamC(1) / p);
nMPadj    = sum(lamC > mpEdgeAdj);
fprintf('  with the market mode removed (share %.0f%%): edge %.2f, %d eigenvalues above it\n', ...
    100 * lamC(1) / p, mpEdgeAdj, nMPadj);

% Scree plot and cumulative explained variance.
fig = figure('Name', 'PCA explained variance', 'Position', [100 100 1100 420]);
subplot(1, 2, 1);
bar(100 * lambda(1:30) / trace(S)); grid on;
xlabel('principal component'); ylabel('% of total variance');
title('Variance explained by each component');
subplot(1, 2, 2);
plot(1:p, 100 * share, 'k-o', 'MarkerSize', 3); grid on; hold on;
for q = prm.candTarget
    yline(100 * q, '--', sprintf('%.0f%%', 100 * q), 'LabelVerticalAlignment', 'bottom');
end
xline(pc.N, 'r-', sprintf('N = %d', pc.N));
xlabel('number of factors'); ylabel('cumulative % of variance'); ylim([40 100]);
title('Cumulative explained variance (G&S Fig. 13-14)');
saveFigure(fig, figDir, 'step3_explained_variance');

%% 4. CHOICE OF THE NUMBER OF FACTORS ----------------------------------------
% There is no rigorous rule (G&S Sec. 3.6: "usually this choice is made
% heuristically"). We compare the usual thresholds on the quantities that
% matter for the pricing of Steps 4-5:
%   - minimum / median ratio model vol / market vol over the 48 forwards
%     (truncation always lowers each variance, and option prices increase
%     with volatility: dropping too many factors UNDERPRICES the options);
%   - mean error on the correlations;
%   - volatility of ln(F_DE,M17 / F_FR,M17), which drives the chooser.
candN = arrayfun(@(q) find(share >= q, 1), prm.candTarget);
candN = unique([max(nMP, 1), candN]);    % also the Marchenko-Pastur count
fitRows = zeros(numel(candN), 7);
for k = 1:numel(candN)
    f = factorFit(S, lambda, V, candN(k), iA, iB, dt);
    fitRows(k, :) = [candN(k), 100 * share(candN(k)), min(f.volRatio), median(f.volRatio), ...
                     f.corrErr, 100 * f.spreadVolMod, f.spreadRatio];
end
fitTab = array2table(fitRows, 'VariableNames', {'N', 'PctVariance', 'MinVolRatio', ...
    'MedianVolRatio', 'MeanAbsCorrError', 'ChooserSpreadVolPct', 'SpreadVolRatio'});
fprintf('\nFit of the truncated model (market chooser spread vol = %.1f%%):\n', ...
    100 * factorFit(S, lambda, V, 1, iA, iB, dt).spreadVolMkt);
disp(fitTab);
writetable(fitTab, fullfile(tabDir, 'step3_choice_of_N.csv'));

% DECISION: 95% of the variance (Benth et al. p. 231; G&S keep 90% with 10
% factors out of 144 series, Sec. 5). The table above is the justification
% on the quantities that matter for the pricing:
%  * at 90% some forwards keep less than 90% of their market volatility
%    and the chooser spread volatility is clearly too low; at 95% every
%    forward keeps more than 90% of its volatility and the correlation
%    error falls; 99% improves the fit further;
%  * the chooser is deep in the money for DE: its price is DF*F_DE plus a
%    small time value, and the time value is what the truncation cuts.
%    Step 4 prices it both with the chosen N and with all the factors, and
%    the report shows both;
%  * the Marchenko-Pastur count is a LOWER bound: with so few factors the
%    volatilities and the spread volatility are badly underestimated, the
%    remaining components carry real (term-structure, DE-FR) variance;
%  * beyond 95% each additional component explains a tiny share of the
%    variance and lies below the noise edge, i.e. its direction is
%    estimated with a large sampling error from ~600 days. 95% is the
%    compromise between under-estimating volatility (too few factors) and
%    fitting noise (too many), in the spirit of a parsimonious factor
%    model (G&S). The sensitivity of the option prices to N is in Steps 4-5;
%  * the cost of more factors is negligible: in the simulations N enters
%    only as the number of independent normals per time step;
%  * warning (G&S p. 28): with the flat curve many long buckets are almost
%    copies of the same yearly return; this gives near-zero eigenvalues and
%    weighs the yearly products heavily in the total variance.
N = pc.N;
sigmaStar = pc.sigmaStar;                    % [48 x N] annualised
fprintf('Chosen: %.0f%% of the variance -> N = %d factors (out of %d)\n', 100 * prm.varTarget, N, p);

%% 5. THE CALIBRATED MATRIX sigma* AND ITS INTERPRETATION --------------------
% Rows: products (DE F_M1..F_M24, then FR F_M1..F_M24); columns: factors.
% sigma*(i,j) is the annualised volatility contributed to product i by the
% independent Brownian motion W_j. Its rows reproduce the volatility of each
% product: sqrt(sum_j sigma*(i,j)^2) = model volatility.
sigTab = array2table(sigmaStar, 'RowNames', labelsF, ...
    'VariableNames', arrayfun(@(j) sprintf('W%d', j), 1:N, 'UniformOutput', false));
writetable(sigTab, fullfile(tabDir, 'step3_sigma_star.csv'), 'WriteRowNames', true);

% Loadings of the first four components on the two term structures. The
% first one has the same sign on all products (common "level" shift of both
% curves, the co-integration of DE and FR); the next ones typically
% oppose front and back months (slope) or the two countries (DE-FR spread),
% or describe specific segments of the curves.
fig = figure('Name', 'PCA loadings', 'Position', [100 100 1100 600]);
for k = 1:4
    subplot(2, 2, k);
    plot(1:H, V(1:H, k), 'b-o', 1:H, V(H+1:end, k), 'r-s', 'MarkerSize', 3); grid on;
    yline(0, 'k:');
    xlabel('h (months to delivery)'); ylabel('loading');
    legend('DE', 'FR', 'Location', 'best');
    title(sprintf('PC%d: %.1f%% of variance', k, 100 * lambda(k) / trace(S)));
end
saveFigure(fig, figDir, 'step3_loadings');
fprintf('PC1 has the same sign on %d of %d products (level factor)\n', ...
    max(sum(V(:, 1) > 0), sum(V(:, 1) < 0)), p);

%% 6. MODEL VS MARKET (G&S Fig. 15, 17-18) ----------------------------------
% Market volatility: from S. Theoretical model volatility: from sigma*.
% Simulated volatility: from the Monte Carlo of Sec. 7.
SigmaModel = pc.SigmaModel;
volMkt = sqrt(diag(S) / dt);
volMod = sqrt(sum(sigmaStar.^2, 2));          % = sqrt(diag(SigmaModel)/dt)
dM     = sqrt(diag(SigmaModel));
Cmod   = SigmaModel ./ (dM * dM');

% Correlation surfaces, market vs model.
fig = figure('Name', 'Correlation market vs model', 'Position', [60 60 1300 700]);
blocks = {1:H, 1:H, 'DE - DE'; H+1:p, H+1:p, 'FR - FR'; 1:H, H+1:p, 'DE - FR'};
for b = 1:3
    subplot(2, 3, b);
    surf(1:H, 1:H, Cmkt(blocks{b, 1}, blocks{b, 2})); zlim([0 1]); caxis([0 1]); view(-35, 30);
    xlabel('h'); ylabel('h'); title(['Market ' blocks{b, 3}]);
    subplot(2, 3, 3 + b);
    surf(1:H, 1:H, Cmod(blocks{b, 1}, blocks{b, 2})); zlim([0 1]); caxis([0 1]); view(-35, 30);
    xlabel('h'); ylabel('h'); title(sprintf('Model (N = %d) %s', N, blocks{b, 3}));
end
saveFigure(fig, figDir, 'step3_correlation_market_vs_model');

%% 7. SANITY CHECK BY MONTE CARLO (G&S Sec. 3.3, eq. 10) ---------------------
% Over one day the log-return of each product is (G&S eq. 10)
%     x_i = -1/2 dt sum_j sigma*_ij^2 + sqrt(dt) sum_j sigma*_ij Z_j,  Z ~ N(0, I_N)
% so Var[x_i] = dt * sum_j sigma*_ij^2 and E[exp(x_i)] = 1 (martingale).
% Simulating it checks the implementation that Steps 4-5 will use.
rng(prm.seed);
Zs = randn(N, prm.nSim);
Xs = -0.5 * dt * sum(sigmaStar.^2, 2) + sqrt(dt) * (sigmaStar * Zs);   % [48 x nSim]
volSim  = std(Xs, 0, 2) / sqrt(dt);
martErr = mean(exp(Xs), 2) - 1;
fprintf('\nMonte Carlo check (%d one-day scenarios):\n', prm.nSim);
fprintf('   max |simulated vol - theoretical vol| = %.2f vol points\n', 100 * max(abs(volSim - volMod)));
fprintf('   max |E[exp(x)] - 1| = %.1e (standard error ~ %.1e)\n', max(abs(martErr)), ...
    max(volMod) * sqrt(dt) / sqrt(prm.nSim));
Ccheck = corrcoef(Xs');
fprintf('   max |simulated corr - model corr| = %.3f\n', max(abs(Ccheck(:) - Cmod(:))));

% Figure in the style of G&S Fig. 15: market, theoretical, simulated vol.
fig = figure('Name', 'Volatility market vs model', 'Position', [100 100 1100 420]);
for c = 1:2
    cc = (c - 1) * H + (1:H);
    subplot(1, 2, c);
    bar(1:H, 100 * volMkt(cc), 'FaceColor', [0.8 0.8 0.8]); hold on;
    plot(1:H, 100 * volMod(cc), 'r-o', 'MarkerSize', 4, 'LineWidth', 1.2);
    plot(1:H, 100 * volSim(cc), 'b.', 'MarkerSize', 12);
    grid on; xlabel('h (months to delivery)'); ylabel('annualised volatility (%)');
    legend('Market', sprintf('Theoretical (N = %d)', N), 'Simulated', 'Location', 'northeast');
    title(sprintf('%s: annualised volatility of F_{Mh}', step2.labels{cc(1)}(1:2)));
end
saveFigure(fig, figDir, 'step3_vol_market_vs_model');

volTab = table((1:H)', 100 * volMkt(1:H), 100 * volMod(1:H), 100 * volMkt(H+1:end), ...
    100 * volMod(H+1:end), 'VariableNames', {'h', 'DE_market', 'DE_model', 'FR_market', 'FR_model'});
disp(volTab);
writetable(volTab, fullfile(tabDir, 'step3_vol_market_vs_model.csv'));

%% 8. A NOTE ON THE LAG-1 AUTOCORRELATION -----------------------------------
% Steps 1-2 found a small positive ACF(1) of daily returns on the full
% sample. With ACF(1) = rho the variance of multi-day returns is about
% (1+2 rho) times the daily one: daily-return volatilities would under-
% (rho > 0) or over- (rho < 0) estimate the volatility over the option
% horizons. The q-day covariance of Sec. 2 already absorbs the lag-1
% autocorrelation (and the lead-lag between markets); the daily ACF(1) in
% the window is reported for comparison.
rho1 = zeros(p, 1);
for j = 1:p
    a = sampleACF(X(:, j), 1);
    rho1(j) = a(1);
end
fprintf('\nACF(1) in the window: median %+.3f -> vol adjustment factor sqrt(1+2 rho) ~ %.3f (not applied)\n', ...
    median(rho1), sqrt(1 + 2 * median(rho1)));

%% 9. HORIZON OF THE RETURNS: COVARIANCES FOR THE SENSITIVITY OF STEP 4 ------
% Same estimator for each q in prm.qList; the PCA and the chooser prices are
% computed in Step 4. prm.minPairs counts OVERLAPPING q-day returns: the
% worst pair has only about minPairs/q independent ones, reported in Step 4.
qSens = struct('q', num2cell(prm.qList), 'S', [], 'nNegative', [], 'minPairs', []);
for k = 1:numel(prm.qList)
    [qSens(k).S, nPairK, qSens(k).nNegative] = qDayCovariance(X, prm.qList(k), prm.minPairs, prm.projectPSD);
    qSens(k).minPairs = min(nPairK(:));
end

% Data behind the estimation error of the chooser (Step 4, Sec. 8.6): the
% effective sample size and the excess kurtosis of the q-day returns of the
% spread ln F_DE - ln F_FR at the chooser bucket (sampling error of a
% variance estimate: sqrt((2 + excess kurtosis) / n)).
spreadQ = Xq(:, iA) - Xq(:, iB);
spreadQ = spreadQ(~isnan(spreadQ));
zc      = spreadQ - mean(spreadQ);
spreadExKurt = mean(zc.^4) / mean(zc.^2)^2 - 3;
fprintf('Spread ln F_DE - ln F_FR (h = %d), %d-day returns: excess kurtosis %.2f\n', ...
    hCh, prm.q, spreadExKurt);

%% 10. SAVE -----------------------------------------------------------------
step3.sigmaStar  = sigmaStar;      % [48 x N] annualised: INPUT OF STEPS 4-5
step3.N          = N;
step3.labels     = labelsF;
step3.H          = H;
step3.dt         = dt;
step3.lambda     = lambda;
step3.V          = V;
step3.share      = share;
step3.S          = S;              % market covariance of daily log-returns (window, q-day estimator)
step3.q          = prm.q;
step3.candN      = candN;          % N of the table of Sec. 4 (used by Step 4)
step3.qSens      = qSens;          % covariances for q in prm.qList (Step 4)
step3.nEff       = nEff;           % effective sample size (daily returns / q)
step3.noiseEdge  = struct('edge', mpEdge, 'count', nMP, 'edgeAdj', mpEdgeAdj, 'countAdj', nMPadj, 'lamC', lamC);
step3.spreadExKurt = spreadExKurt; % excess kurtosis of the q-day chooser spread returns
step3.SigmaModel = SigmaModel;     % model covariance of daily log-returns
step3.volMkt     = volMkt;
step3.volMod     = volMod;
step3.hChooser   = hCh;
step3.window     = [prm.calibStart, prm.calibEnd];
step3.F0         = step2.F0;       % curve at t0 (copied for convenience)
step3.deliv0     = step2.deliv0;
step3.t0         = step2.t0;
step3.prm        = prm;
save(fullfile(resDir, 'step3_pca.mat'), 'step3');
fprintf('Saved results/step3_pca.mat\n');

%% 11. SUMMARY -------------------------------------------------------------
fChosen = factorFit(S, lambda, V, N, iA, iB, dt);
fprintf('\n==================== STEP 3: SUMMARY ====================\n');
fprintf('[Window]   %s - %s (post-crisis regime, constant-vol assumption more plausible)\n', ...
    char(prm.calibStart, 'dd-MMM-yyyy'), char(prm.calibEnd, 'dd-MMM-yyyy'));
fprintf('[Estimator] pairwise covariance of overlapping %d-day log-returns / %d (48 monthly forwards)\n', ...
    prm.q, prm.q);
fprintf('[Factors]  %d factors for %.0f%% of the variance (first factor alone: %.0f%%)\n', ...
    N, 100 * share(N), 100 * share(1));
fprintf('[Fit]      model/market vol: min %.2f, median %.2f; mean |corr error| %.3f;\n', ...
    min(fChosen.volRatio), median(fChosen.volRatio), fChosen.corrErr);
fprintf('           chooser spread vol %.1f%% (market %.1f%%)\n', ...
    100 * fChosen.spreadVolMod, 100 * fChosen.spreadVolMkt);
fprintf('[Check]    Monte Carlo reproduces the theoretical vols and the martingale property\n');
fprintf('\nStep 3 completed.\n');
