%% =========================================================================
%  STEP 4 - CHOOSER OPTION ON GERMAN AND FRENCH MONTHLY FORWARDS
%  Computational Finance 2026-2027 - Energy finance project
%
%  CONTRACT (project text)
%  -----------------------
%      payoff at T0 = max( F_T0,1 , F_T0,2 )
%  F_1 = German, F_2 = French monthly base-load forward with delivery in
%  April 2027; expiry T0 = 05-Feb-2027; valuation date t0 = 05-Nov-2025.
%  The holder chooses, at T0, the more valuable of the two forwards: the
%  payoff (EUR/MWh, cash-settled at T0) is the larger of the two prices.
%
%  QUESTIONS
%    (a) Are there upper and lower bounds for the price?
%    (b) Does an explicit formula exist, or is Monte Carlo needed?
%  ANSWERS (developed below)
%    (a) Yes: model-free no-arbitrage bounds DF*max(F1,F2) <= price <=
%        DF*(F1+F2); tighter bounds if the marginal volatilities are known
%        but the correlation is not (rho = +1 / rho = -1).
%    (b) Yes: in the G&S model the two forwards are jointly lognormal with
%        deterministic (step-wise) volatilities, so max(F1,F2) = F2 +
%        (F1-F2)^+ is priced exactly by Margrabe's exchange-option formula
%        with the integrated volatility of ln(F1/F2). Monte Carlo is not
%        needed, but it is used here as an independent check (and it would
%        become necessary with path-dependent features or non-Gaussian
%        dynamics).
%
%  SENSITIVITIES: number of factors (the candidates of Step 3), correlation,
%  interest rate, horizon q of the returns of the covariance, a seasonal
%  proxy of the 2027 curve and the estimation error of the spread
%  volatility (Sec. 8).
%
%  INPUT : results/step3_pca.mat (sigma*, curve at t0)
%  OUTPUT: results/step4_chooser.mat, results/figures/step4_*.png,
%          results/tables/step4_*.csv
%  =========================================================================

%% 0. SETUP ----------------------------------------------------------------
clearvars; close all; clc;

rootDir = fileparts(mfilename('fullpath'));
if isempty(rootDir)
    rootDir = pwd;
end
addpath(fullfile(rootDir, 'functions'));
[resDir, figDir, tabDir] = projectFolders(rootDir);   % results/ unless a driver redirects it

s3file = fullfile(resDir, 'step3_pca.mat');
if ~exist(s3file, 'file')
    error('Step4:missingStep3', 'Run Step3_PCA.m first (%s not found).', s3file);
end
load(s3file, 'step3');

% ---------------- Parameters ---------------------------------------------
prm.t0       = step3.prm.t0;            % valuation date, set in Step 2
prm.T0       = datetime(2027, 2, 5);    % expiry of the chooser
% Delivery period of the two forwards: the April-2027 month (see Sec. 1).
% Only a period equal to one calendar month is implemented (see Sec. 1).
prm.deliveryStart = step3.prm.chooserDelivery;   % set in Step 2
prm.deliveryEnd   = datetime(year(prm.deliveryStart), month(prm.deliveryStart), ...
                             eomday(year(prm.deliveryStart), month(prm.deliveryStart)));
% Risk-free rate for discounting the payoff paid at T0. The project gives no
% rate: we use 2% (continuously compounded), the level of the euro
% short-term rates at the valuation date (ECB deposit facility rate at
% 2.00% since June 2025). The rate only enters the discount factor, not the
% option value in forward terms (see margrabeChooser); its effect is shown
% in Sec. 8.
prm.r        = 0.02;                    % continuously compounded
prm.nSimList = [1e3 1e4 1e5 1e6];       % Monte Carlo convergence study
prm.batch    = 1e5;
prm.seed     = 42;
prm.nRep     = 20;                      % independent replications of the MC check
prm.nRepSim  = 1e5;                     % scenarios per replication
prm.Nsens    = step3.candN;             % numbers of factors of the Step 3 table
prm.seasonRefYear = 2026;               % year whose quarter/Cal shape is applied to 2027 (Sec. 8.5)
prm = applyOverrides(prm, 'step4');     % no effect unless set by runRobustness.m

dt        = step3.dt;
H         = step3.H;
sigmaStar = step3.sigmaStar;            % [48 x N] calibrated in Step 3
N         = step3.N;

fprintf('==================== STEP 4: CHOOSER OPTION ====================\n');

%% 1. UNDERLYINGS AND THE "5 APRIL" ISSUE ------------------------------------
% The project speaks of "monthly forwards with delivery starting on the 5th
% of April 2027". Monthly base-load contracts deliver over a whole calendar
% month, i.e. from the 1st: there is no listed monthly product starting on
% the 5th. We take the April-2027 monthly forward (delivery 01-Apr-2027 to
% 30-Apr-2027), the only quoted product consistent with the text.
% The ambiguity has NO impact on the price within the G&S framework: the
% curve is step-wise constant within each month (Sec. 4.1.1), so a swap
% delivering from 5 to 30 April has the same forward price as the whole
% month, and in the model it has the same dynamics (same bucket, same
% loadings). It would matter only with a daily-shaped curve (e.g. smooth
% curves with weekday/weekend profiles, Benth et al. Ch. 7).
% If instead the period were 05-Apr-2027 to 04-May-2027, the underlying
% would be a day-weighted average of the April and May forwards: not
% lognormal, so no Margrabe formula (Monte Carlo or moment matching, Benth
% et al. p. 259-261). This alternative is NOT implemented.
isOneMonth = day(prm.deliveryStart) == 1 && year(prm.deliveryEnd) == year(prm.deliveryStart) && ...
    month(prm.deliveryEnd) == month(prm.deliveryStart) && ...
    day(prm.deliveryEnd) == eomday(year(prm.deliveryStart), month(prm.deliveryStart));
if ~isOneMonth
    error('Step4:deliveryPeriod', ['Only a delivery period equal to one calendar month is ' ...
        'implemented (average of two monthly forwards: not implemented).']);
end
prm.delivery = prm.deliveryStart;              % first day of the delivery month
hCh = find(step3.deliv0 == prm.delivery);      % bucket of April 2027 at t0 (h = 17)
if isempty(hCh)
    error('Step4:delivery', 'The delivery month %s is not in the curve of t0.', char(prm.delivery, 'MMM-yyyy'));
end
F1  = step3.F0(hCh, 1);                        % DE April-2027 forward at t0
F2  = step3.F0(hCh, 2);                        % FR April-2027 forward at t0
fprintf('Underlyings: April-2027 monthly forwards, F_DE(t0) = %.2f, F_FR(t0) = %.2f EUR/MWh\n', F1, F2);
fprintf('  (curve of %s, last available settlement before t0 = %s)\n', ...
    char(step3.t0, 'dd-MMM-yyyy'), char(prm.t0, 'dd-MMM-yyyy'));
% Note: in the curve of t0 both values come from the Cal-2027 yearly
% products (flat within 2027, Step 2): the market quotes no finer product
% for April 2027 at t0.

%% 2. TIME SCHEDULE AND VOLATILITY PATH ------------------------------------
% Between t0 and T0 the April-2027 forwards move along the term structure
% from bucket h = 17 (November 2025) to h = 2 (February 2027): their
% volatility increases as delivery approaches (Samuelson effect).
delivIdx = 12 * year(prm.delivery) + month(prm.delivery) - 1;
[hList, nDays] = bucketSchedule(prm.t0, prm.T0, delivIdx);
if any(hList < 1 | hList > H)
    error('Step4:bucket', 'Buckets outside 1..%d: the model is not calibrated there.', H);
end
dtSteps = nDays * dt;                          % years spent in each bucket
tauDiff = sum(dtSteps);                        % diffusion time (trading-day years)
tauDisc = days(prm.T0 - prm.t0) / 365;         % discounting time (ACT/365)
DF      = exp(-prm.r * tauDisc);
rows    = [hList'; H + hList'];                % rows of sigma*: DE bucket h, FR bucket h
schedTab = table(hList, nDays, sqrt(sum(sigmaStar(hList, :).^2, 2)) * 100, ...
    sqrt(sum(sigmaStar(H + hList, :).^2, 2)) * 100, ...
    'VariableNames', {'Bucket_h', 'TradingDays', 'VolDE_pct', 'VolFR_pct'});
fprintf('Trading days in (t0, T0]: %d -> diffusion time %.4f years; discounting time %.4f years, DF = %.5f\n', ...
    sum(nDays), tauDiff, tauDisc, DF);
disp(schedTab);
writetable(schedTab, fullfile(tabDir, 'step4_schedule.csv'));

%% 3. DISTRIBUTION OF THE TWO FORWARDS AT T0 --------------------------------
% ln F_DE(T0), ln F_FR(T0) are jointly Gaussian with covariance Cint
% (integrated over the schedule, Ito isometry, G&S eq. 11).
Cint  = integratedCov(sigmaStar, rows, dtSteps);
s1    = sqrt(Cint(1, 1));                      % total std of ln F_DE(T0)
s2    = sqrt(Cint(2, 2));                      % total std of ln F_FR(T0)
rhoT  = Cint(1, 2) / (s1 * s2);                % terminal correlation
v     = sqrt(Cint(1, 1) + Cint(2, 2) - 2 * Cint(1, 2));   % std of ln(F_DE/F_FR)
fprintf('\nAverage volatilities over (t0, T0]: DE %.1f%%, FR %.1f%%; terminal correlation %.3f\n', ...
    100 * s1 / sqrt(tauDiff), 100 * s2 / sqrt(tauDiff), rhoT);
fprintf('Std of ln(F_DE/F_FR) at T0: v = %.4f (spread volatility %.1f%% p.a.)\n', v, 100 * v / sqrt(tauDiff));

%% 4. BOUNDS (question a) -----------------------------------------------------
% 4.1 Model-free bounds (only no-arbitrage + forwards are martingales):
%     max(F1(T),F2(T)) >= F_i(T)  =>  price >= DF * F_i(t0), i = 1,2
%     max(F1(T),F2(T)) <= F1(T) + F2(T) (prices are positive) => price <= DF*(F1+F2)
%     The lower bound is also Jensen's inequality: E[max] >= max(E).
lbFree = DF * max(F1, F2);
ubFree = DF * (F1 + F2);
% 4.2 Bounds given the marginal volatilities (correlation unknown): the
%     price increases with v, and v^2 = s1^2 + s2^2 - 2 rho s1 s2 is
%     smallest for rho = +1 (v = |s1 - s2|) and largest for rho = -1
%     (v = s1 + s2). These are the bounds an option trader would quote if
%     he trusted the volatilities of the two markets but not their
%     correlation.
lbRho = margrabeChooser(F1, F2, abs(s1 - s2), DF);
ubRho = margrabeChooser(F1, F2, s1 + s2, DF);
fprintf('\n(a) Bounds:\n');
fprintf('   model-free     : %.4f <= price <= %.4f EUR/MWh\n', lbFree, ubFree);
fprintf('   given the vols : %.4f <= price <= %.4f EUR/MWh (rho = +1 / rho = -1)\n', lbRho, ubRho);

%% 5. EXPLICIT FORMULA (question b) ------------------------------------------
% Margrabe: price = DF * ( F1 N(d1) + F2 N(-d2) ), see margrabeChooser.
% Why it is exact here: (i) the forwards are martingales under Q (G&S drift
% condition, eq. 2); (ii) their log-prices at T0 are jointly Gaussian because
% the volatilities are deterministic (step-wise in time to delivery) and the
% drivers are Brownian motions; (iii) Margrabe's formula only needs the
% variance of ln(F1/F2) at T0, which is v^2 = int ||sigma_DE - sigma_FR||^2 dt
% and it holds with time-dependent, multi-factor volatilities.
[priceExact, d1, d2, exchPart] = margrabeChooser(F1, F2, v, DF);
fprintf('\n(b) Explicit formula (Margrabe with integrated volatility):\n');
fprintf('   price = %.4f EUR/MWh  =  DF*F_FR (%.4f) + exchange option (%.4f)\n', ...
    priceExact, DF * F2, exchPart);
fprintf('   d1 = %.4f, d2 = %.4f; time value over the lower bound: %.4f EUR/MWh\n', ...
    d1, d2, priceExact - lbFree);

%% 6. MONTE CARLO (independent check) ----------------------------------------
% Exact simulation of the two forwards at T0 (simulateTerminalForwards),
% antithetic variates, payoff discounted. Standard errors are computed from
% the averages of the antithetic pairs (which are i.i.d.).
%
% Control variates. The discounted terminal forwards DF*F_DE(T0) and
% DF*F_FR(T0) are simulated together with the payoff and their exact means
% are known (DF*F_i(t0): the forwards are martingales). The estimator
%     Y_cv = Y - beta' (C - E[C]),   beta = regression of Y on C,
% has the same mean as Y and a much smaller variance, because the payoff
% max(F_DE, F_FR) is strongly correlated with the two forwards. It also
% corrects the sampling error in the simulated means of the forwards (test
% T7 below), which is the main source of Monte Carlo error for this payoff.
% (beta is estimated on the same sample: the induced bias is O(1/n),
% negligible here.)
% Accuracy is judged with the z-score (MC - exact)/stderr: under correct
% implementation it is a standard normal draw, so |z| > 1.96 happens in
% about 5% of the runs by pure chance.
mcRows = zeros(numel(prm.nSimList), 7);
for k = 1:numel(prm.nSimList)
    n = prm.nSimList(k);
    rng(prm.seed);
    FT  = simulateTerminalForwards([F1; F2], sigmaStar, rows, dtSteps, n, true, prm.batch);
    pay = DF * max(FT(1, :), FT(2, :))';                       % [n x 1]
    pairAvg = 0.5 * (pay(1:n/2) + pay(n/2+1:end));
    se  = std(pairAvg) / sqrt(n / 2);
    Cm  = [DF * FT(1, :)' - DF * F1, DF * FT(2, :)' - DF * F2]; % control variates, mean 0
    beta  = (Cm - mean(Cm, 1)) \ (pay - mean(pay));             % least-squares coefficients
    payCV = pay - Cm * beta;
    pairCV = 0.5 * (payCV(1:n/2) + payCV(n/2+1:end));
    seCV  = std(pairCV) / sqrt(n / 2);
    mcRows(k, :) = [n, mean(pay), se, mean(payCV), seCV, ...
                    (mean(pay) - priceExact) / se, (mean(payCV) - priceExact) / seCV];
end
mcTab = array2table(mcRows, 'VariableNames', {'nSim', 'PriceMC', 'StdError', ...
    'PriceMC_CV', 'StdError_CV', 'z_plain', 'z_CV'});
fprintf('\nMonte Carlo (exact simulation, antithetic variates; CV = with control variates):\n');
disp(mcTab);
writetable(mcTab, fullfile(tabDir, 'step4_montecarlo.csv'));
FTbig = FT;                                    % largest run, kept for the figures
probDE = mean(FTbig(1, :) > FTbig(2, :));
fprintf('Largest run: |z| = %.2f (plain), %.2f (control variates); |z| < 1.96 expected in 95%% of runs\n', ...
    abs(mcRows(end, 6)), abs(mcRows(end, 7)));
fprintf('Control variates reduce the variance by a factor %.1f (beta = [%.3f %.3f])\n', ...
    (mcRows(end, 3) / mcRows(end, 5))^2, beta(1), beta(2));
fprintf('Simulated probability that the German forward is chosen: %.3f\n', probDE);

% Is a single |z| > 1.96 just chance? Independent replications: the
% z-scores of R runs with DIFFERENT seeds must look like N(0,1) draws (mean
% ~0, std ~1, about 5% beyond 1.96) and the pooled estimate, whose standard
% error is sqrt(R) times smaller, must agree with the exact price. A
% systematic bias of the simulator would instead shift ALL the z-scores.
zRep = zeros(prm.nRep, 1);  pRep = zeros(prm.nRep, 1);  sRep = zeros(prm.nRep, 1);
for rr = 1:prm.nRep
    rng(1000 + rr);                                       % independent seeds
    FTr  = simulateTerminalForwards([F1; F2], sigmaStar, rows, dtSteps, prm.nRepSim, true, prm.batch);
    payr = DF * max(FTr(1, :), FTr(2, :))';
    Cr   = [DF * FTr(1, :)' - DF * F1, DF * FTr(2, :)' - DF * F2];
    br   = (Cr - mean(Cr, 1)) \ (payr - mean(payr));
    ycv  = payr - Cr * br;
    m2   = prm.nRepSim / 2;
    pRep(rr) = mean(ycv);
    sRep(rr) = std(0.5 * (ycv(1:m2) + ycv(m2+1:end))) / sqrt(m2);
    zRep(rr) = (pRep(rr) - priceExact) / sRep(rr);
end
pooled   = mean(pRep);
pooledSE = sqrt(sum(sRep.^2)) / prm.nRep;
fprintf('\n%d independent replications x %d sims (control variates):\n', prm.nRep, prm.nRepSim);
fprintf('   z-scores: mean %+.2f, std %.2f, share |z| > 1.96: %.0f%% (N(0,1): 0, 1, 5%%)\n', ...
    mean(zRep), std(zRep), 100 * mean(abs(zRep) > 1.96));
fprintf('   pooled price %.4f +- %.4f (95%% CI; z = %+.2f) vs exact %.4f\n', ...
    pooled, 1.96 * pooledSE, (pooled - priceExact) / pooledSE, priceExact);
repTab = table((1:prm.nRep)', 1000 + (1:prm.nRep)', pRep, sRep, zRep, 'VariableNames', ...
    {'Replication', 'Seed', 'PriceMC_CV', 'StdError_CV', 'z'});
writetable(repTab, fullfile(tabDir, 'step4_mc_replications.csv'));

% Variance reduction of the antithetic variates (same number of payoffs).
rng(prm.seed);
FTplain  = simulateTerminalForwards([F1; F2], sigmaStar, rows, dtSteps, prm.nSimList(end), false, prm.batch);
payPlain = DF * max(FTplain(1, :), FTplain(2, :));
sePlain  = std(payPlain) / sqrt(numel(payPlain));
fprintf('Std error without antithetic: %.4f, with: %.4f (variance ratio %.2f)\n', ...
    sePlain, mcRows(end, 3), (sePlain / mcRows(end, 3))^2);

fig = figure('Name', 'Chooser Monte Carlo', 'Position', [100 100 1100 420]);
subplot(1, 2, 1);
errorbar(log10(mcRows(:, 1)) - 0.03, mcRows(:, 2), 1.96 * mcRows(:, 3), 'bo-'); hold on; grid on;
errorbar(log10(mcRows(:, 1)) + 0.03, mcRows(:, 4), 1.96 * mcRows(:, 5), 'gs-');
yline(priceExact, 'r-', 'Margrabe'); yline(lbFree, 'k--', 'lower bound');
xlabel('log_{10}(number of simulations)'); ylabel('price (EUR/MWh)');
legend('plain (antithetic)', 'control variates', 'Location', 'best');
title('Monte Carlo convergence (95% CI)');
subplot(1, 2, 2);
nShow = 5000;
scatter(FTbig(2, 1:nShow), FTbig(1, 1:nShow), 4, 'filled', 'MarkerFaceAlpha', 0.3); hold on; grid on;
mx = prctile_base([FTbig(1, 1:nShow), FTbig(2, 1:nShow)], 0.995);
plot([0 mx], [0 mx], 'r-', 'LineWidth', 1.2); axis([0 mx 0 mx]);
xlabel('F_{FR}(T_0)'); ylabel('F_{DE}(T_0)');
title(sprintf('Simulated forwards at T_0: DE chosen above the diagonal (%.0f%%)', 100 * probDE));
saveFigure(fig, figDir, 'step4_montecarlo');

%% 7. TESTS IN SITUATIONS WITH A KNOWN ANSWER --------------------------------
% (project hint: "test the pricing function in a situation for which you
% have an idea of the correct price")
fprintf('\nTests of the pricing functions:\n');
% T1: no dispersion between the two forwards (v = 0): price = DF*max(F1,F2).
fprintf('   T1 v = 0           : %.6f vs DF*max = %.6f\n', margrabeChooser(F1, F2, 0, DF), lbFree);
% T2: v very small: the formula must converge continuously to T1.
fprintf('   T2 v = 1e-6        : %.6f vs DF*max = %.6f\n', margrabeChooser(F1, F2, 1e-6, DF), lbFree);
% T3: v very large: the price tends to the upper bound DF*(F1+F2).
fprintf('   T3 v = 20          : %.6f vs DF*(F1+F2) = %.6f\n', margrabeChooser(F1, F2, 20, DF), ubFree);
% T4: one forward worthless: the chooser is just the other forward.
fprintf('   T4 F_FR = 1e-8     : %.6f vs DF*F_DE = %.6f\n', margrabeChooser(F1, 1e-8, v, DF), DF * F1);
% T5: symmetry: exchanging the roles of F1 and F2 gives the same price.
fprintf('   T5 symmetry        : %.6f vs %.6f\n', margrabeChooser(F2, F1, v, DF), priceExact);
% T6: Monte Carlo with identical loadings for DE and FR (perfectly dependent
%     forwards, v = 0): every scenario keeps the ratio F_DE/F_FR fixed.
rng(prm.seed);
FTt = simulateTerminalForwards([F1; F2], sigmaStar, [hList'; hList'], dtSteps, 1e5, true, prm.batch);
fprintf('   T6 MC, same loadings: %.4f vs DF*max = %.4f\n', mean(DF * max(FTt(1, :), FTt(2, :))), lbFree);
% T8: distribution of the simulated log-prices vs the integrated covariance
%     used by the closed form (checks the simulator independently of the payoff).
Ls  = log(FTbig ./ [F1; F2]);
Csim = cov(Ls');
fprintf('   T8 Var ln F_DE: %.5f vs %.5f | Var ln F_FR: %.5f vs %.5f | std ln(F_DE/F_FR): %.5f vs %.5f\n', ...
    Csim(1, 1), Cint(1, 1), Csim(2, 2), Cint(2, 2), std(Ls(1, :) - Ls(2, :)), v);
% T7: martingale property of the simulated forwards.
fprintf('   T7 E[F(T0)]/F(t0)  : DE %.4f, FR %.4f (should be 1)\n', ...
    mean(FTbig(1, :)) / F1, mean(FTbig(2, :)) / F2);

%% 8. SENSITIVITY --------------------------------------------------------------
% 8.1 Number of PCA factors: truncation lowers the spread volatility (Step 3),
%     hence the price. "All" = full covariance (all positive eigenvalues).
lam = step3.lambda;
Vv  = step3.V;
nPos = sum(lam > 1e-12 * lam(1));      % positive eigenvalues, as in pcaCalibration
Nlist = unique([prm.Nsens, N, nPos]);
sensRows = zeros(numel(Nlist), 5);
for k = 1:numel(Nlist)
    Nk  = Nlist(k);
    sigK = Vv(:, 1:Nk) .* sqrt(lam(1:Nk)') / sqrt(dt);
    Ck  = integratedCov(sigK, rows, dtSteps);
    vk  = sqrt(Ck(1, 1) + Ck(2, 2) - 2 * Ck(1, 2));
    priceK = margrabeChooser(F1, F2, vk, DF);
    sensRows(k, :) = [Nk, 100 * vk / sqrt(tauDiff), Ck(1, 2) / sqrt(Ck(1, 1) * Ck(2, 2)), ...
                      priceK, priceK - lbFree];
end
sensTab = array2table(sensRows, 'VariableNames', {'N', 'SpreadVolPct', 'TerminalCorr', 'Price', 'TimeValue'});
fprintf('\nSensitivity to the number of factors (N = %d chosen in Step 3; last row = all factors):\n', N);
disp(sensTab);
writetable(sensTab, fullfile(tabDir, 'step4_sensitivity_N.csv'));

% 8.2 Correlation: price as a function of the terminal correlation, with
%     the marginal volatilities fixed at their model values.
rhoGrid   = linspace(-1, 1, 201);
priceGrid = arrayfun(@(rh) margrabeChooser(F1, F2, sqrt(max(s1^2 + s2^2 - 2 * rh * s1 * s2, 0)), DF), rhoGrid);
fig = figure('Name', 'Chooser vs correlation', 'Position', [100 100 800 420]);
plot(rhoGrid, priceGrid, 'b-', 'LineWidth', 1.5); hold on; grid on;
plot(rhoT, priceExact, 'ro', 'MarkerFaceColor', 'r');
yline(lbFree, 'k--', 'model-free lower bound');
xlabel('terminal correlation \rho(ln F_{DE}, ln F_{FR})'); ylabel('price (EUR/MWh)');
title(sprintf('Chooser price vs correlation (model: \\rho = %.2f, price %.2f)', rhoT, priceExact));
saveFigure(fig, figDir, 'step4_price_vs_correlation');

% 8.3 Interest rate: only through DF.
fprintf('Price with r = 0%%: %.4f, r = %.1f%% (used): %.4f, r = 4%%: %.4f EUR/MWh\n', ...
    margrabeChooser(F1, F2, v, 1), 100 * prm.r, priceExact, margrabeChooser(F1, F2, v, exp(-0.04 * tauDisc)));

% 8.4 Horizon of the returns used for the covariance (choice C1).
%     For each q of Step 3: PCA with the same share of variance, price with
%     the N factors it selects and with all the factors.
qRows = zeros(numel(step3.qSens), 9);
for k = 1:numel(step3.qSens)
    pcK  = pcaCalibration(step3.qSens(k).S, dt, step3.prm.varTarget);
    nAll = pcK.nPos;
    sigAll = pcK.V(:, 1:nAll) .* sqrt(pcK.lambda(1:nAll)') / sqrt(dt);
    [priceN, ~, ~]       = chooserPrice(pcK.sigmaStar, rows, dtSteps, F1, F2, DF);
    [priceAll, vAll, rhoAll] = chooserPrice(sigAll, rows, dtSteps, F1, F2, DF);
    qRows(k, :) = [step3.qSens(k).q, pcK.N, priceN, priceAll, rhoAll, ...
                   100 * vAll / sqrt(tauDiff), step3.qSens(k).nNegative, ...
                   step3.qSens(k).minPairs, step3.qSens(k).minPairs / step3.qSens(k).q];
end
% MinPairs: overlapping q-day returns of the worst pair; MinIndepObs = MinPairs/q,
% about the number of independent observations behind that entry.
qTab = array2table(qRows, 'VariableNames', {'q', 'N', 'Price_N', 'Price_allFactors', ...
    'TerminalCorr_all', 'SpreadVolPct_all', 'NegativeEigSetToZero', 'MinPairs', 'MinIndepObs'});
fprintf('\nSensitivity to the horizon q of the returns (q = %d chosen in Step 3):\n', step3.q);
disp(qTab);
writetable(qTab, fullfile(tabDir, 'step4_sensitivity_q.csv'));

% 8.5 Seasonality of the 2027 curve. At t0 April 2027 is
%     priced only by Cal-2027, so the flat curve gives it the Cal level. As an
%     order of magnitude, April 2027 gets the Q2/Cal ratio of the 2026 curve
%     (seasonalForward). It is a proxy, not a model of the seasonality.
[F1s, ratioDE] = seasonalForward(step3.F0(:, 1), step3.deliv0, prm.delivery, prm.seasonRefYear);
[F2s, ratioFR] = seasonalForward(step3.F0(:, 2), step3.deliv0, prm.delivery, prm.seasonRefYear);
priceSeason = margrabeChooser(F1s, F2s, v, DF);
fprintf(['Seasonal proxy (Q%d/Cal ratios of %d: DE %.3f, FR %.3f): F_DE = %.2f, F_FR = %.2f,\n' ...
         '   price %.4f EUR/MWh (flat curve %.4f)\n'], quarter(prm.delivery), prm.seasonRefYear, ...
    ratioDE, ratioFR, F1s, F2s, priceSeason, priceExact);

% 8.6 Estimation error of the spread volatility. sigma* is estimated from a
%     finite sample, so the spread volatility v carries a sampling error.
%     First-order approximation: with n independent observations the
%     relative standard error of a variance estimate is sqrt((2 + kappa)/n)
%     (kappa = excess kurtosis; 0 for Gaussian returns), so that of a
%     volatility is half of it, delta = sqrt((2 + kappa)/n) / 2. Two sample
%     sizes: the effective one of Step 3 (daily returns in the window / q)
%     and the worst pair of the covariance (minPairs / q). The price is then
%     recomputed at v (1 -/+ delta). This ignores the error of the factor
%     directions and of the curve level: it is an order of magnitude, not
%     a confidence interval of the model.
kSpread = max(step3.spreadExKurt, 0);
iq      = find([step3.qSens.q] == step3.q, 1);
nList   = [step3.nEff, step3.qSens(iq).minPairs / step3.q];
nameN   = {'effective sample (n/q)', 'worst pair (minPairs/q)'};
errRows = zeros(2 * numel(nList), 5);
for k = 1:numel(nList)
    for g = 1:2
        kap   = (g - 1) * kSpread;                % Gaussian, then with the measured kurtosis
        delta = sqrt((2 + kap) / nList(k)) / 2;
        errRows(2 * (k - 1) + g, :) = [nList(k), kap, 100 * delta, ...
            margrabeChooser(F1, F2, v * (1 - delta), DF), margrabeChooser(F1, F2, v * (1 + delta), DF)];
    end
end
errTab = array2table(errRows, 'VariableNames', {'nIndep', 'ExcessKurtosis', 'RelErrVolPct', ...
    'PriceVolDown', 'PriceVolUp'});
errTab.Sample = reshape(repmat(nameN, 2, 1), [], 1);
fprintf('\nEstimation error of the spread volatility (first order, price at v(1 -/+ delta)):\n');
disp(errTab);
writetable(errTab, fullfile(tabDir, 'step4_estimation_error.csv'));

% 8.7 Time convention. Variance accrues on trading days (1/252, as in the
%     calibration); accruing it on the ACT/365 time to expiry instead scales
%     the variance by tauDisc / tauDiff.
priceAct365 = margrabeChooser(F1, F2, v * sqrt(tauDisc / tauDiff), DF);
fprintf('Time convention: variance on ACT/365 instead of trading days: price %.4f (%+.4f EUR/MWh)\n', ...
    priceAct365, priceAct365 - priceExact);

%% 9. SAVE ---------------------------------------------------------------------
step4.prm        = prm;
step4.F          = [F1; F2];
step4.hList      = hList;
step4.nDays      = nDays;
step4.Cint       = Cint;
step4.v          = v;
step4.DF         = DF;
step4.priceExact = priceExact;
step4.bounds     = [lbFree, ubFree; lbRho, ubRho];
step4.mc         = mcTab;
step4.mcRep      = repTab;
step4.sensN      = sensTab;
step4.sensQ      = qTab;
step4.seasonal   = struct('F', [F1s; F2s], 'ratio', [ratioDE; ratioFR], 'price', priceSeason);
step4.estError   = errTab;
step4.priceAct365 = priceAct365;
save(fullfile(resDir, 'step4_chooser.mat'), 'step4');
fprintf('Saved results/step4_chooser.mat\n');

%% 10. SUMMARY -----------------------------------------------------------------
fprintf('\n==================== STEP 4: SUMMARY ====================\n');
fprintf('Chooser max(F_DE, F_FR), April-2027 forwards, expiry %s, N = %d factors\n', ...
    char(prm.T0, 'dd-MMM-yyyy'), N);
fprintf('(a) Bounds: %.2f <= price <= %.2f (model-free); %.2f <= price <= %.2f (given the lognormal marginals)\n', ...
    lbFree, ubFree, lbRho, ubRho);
fprintf('(b) Explicit Margrabe price: %.4f EUR/MWh; Monte Carlo (control variates) %.4f +- %.4f (95%% CI, 1e6 sims)\n', ...
    priceExact, mcRows(end, 4), 1.96 * mcRows(end, 5));
fprintf('    Monte Carlo is not needed for this payoff: it confirms the closed form.\n');
fprintf('    With all factors the price is %.4f: truncation to N = %d lowers it by %.2f%%.\n', ...
    sensRows(end, 4), N, 100 * (1 - priceExact / sensRows(end, 4)));
% The chooser is deep in the money: the price is the lower bound plus a small
% time value, and the truncation cuts a large share of the time value.
fprintf('    Time value above DF*max(F) = %.4f: %.4f with N = %d, %.4f with all factors (%.0f%% lost)\n', ...
    lbFree, priceExact - lbFree, N, sensRows(end, 5), 100 * (1 - (priceExact - lbFree) / sensRows(end, 5)));
fprintf('\nStep 4 completed.\n');

%% Local helpers --------------------------------------------------------------
function [price, v, rho] = chooserPrice(sig, rows, dtSteps, F1, F2, DF)
%CHOOSERPRICE Margrabe price of the chooser for a given loading matrix sigma*.
    C   = integratedCov(sig, rows, dtSteps);
    v   = sqrt(C(1, 1) + C(2, 2) - 2 * C(1, 2));
    rho = C(1, 2) / sqrt(C(1, 1) * C(2, 2));
    price = margrabeChooser(F1, F2, v, DF);
end

function q = prctile_base(x, p)
%PRCTILE_BASE Empirical quantile without the Statistics Toolbox (used for axis limits).
    x = sort(x(:));
    q = x(max(1, ceil(p * numel(x))));
end
