%% =========================================================================
%  STEP 5 - DAILY SWING OPTION ON THE GERMAN SPOT (G&S Sec. 3.4 and 5.2)
%  Computational Finance 2026-2027 - Energy finance project
%
%  CONTRACT (project text + G&S Sec. 5.2)
%  --------------------------------------
%  Delivery period: 01-Nov-2027 ... 30-Nov-2027 (D = 30 daily exercise dates).
%  Underlying: German daily spot price S(t) (G&S spot dynamics, Sec. 3.4).
%  On each day the holder may exercise at most one right:
%     upswing   -> receives Q (S(t) - K)^+
%     downswing -> receives Q (K - S(t))^+
%  with at most u_max upswings and d_max downswings over the period.
%  Parameters: Q = 1 MWh, K = 40 EUR/MWh, u_max = d_max = N = 15, and the
%  price must be shown as a function of N (as in G&S Table 6 / Fig. 24,
%  where u_max and d_max vary together).
%  Note: G&S write (S(t)-K)^+ for both legs; the downswing payoff is
%  (K - S(t))^+, as in Dorr (2003) and in the G&S bounds (American/European
%  CALL + PUT).
%
%  KEY SIMPLIFICATION (exact). The upswing and downswing payoffs are never
%  positive on the same day (one needs S > K, the other S < K). Exercising
%  a right with zero payoff is never useful, so the constraint "at most one
%  exercise per day" never binds: the optimal policy is the optimal
%  CALL-swing with u_max rights plus the optimal PUT-swing with d_max
%  rights, managed independently. Therefore
%        Swing(N, N) = SwingCall(N) + SwingPut(N),
%  and everything below is computed for the two one-sided swings.
%  Consequences (the tests suggested by the project):
%    * N = D = 30: every positive payoff can be collected, the swing is the
%      strip of European calls and puts on every day (closed form, Black);
%    * N = 1: one right per side = American (daily Bermudan) call + put.
%
%  METHODS
%   - Longstaff-Schwartz Monte Carlo extended to multiple exercise rights
%     (Dorr 2003), as in G&S Sec. 5.2 -> the method required by the project;
%   - dynamic programming on a 1-D grid -> accurate benchmark (possible
%     because the spot of one market is a one-dimensional Gaussian random walk
%     in log scale within the delivery month);
%   - closed-form European strips, static lower bound, perfect-foresight
%     upper bound -> bounds and tests.
%
%  INTERPRETATION CHOICES AS PARAMETERS (the project text leaves them open)
%    meaning of N: prm.rightsMode = 'separate' (u_max = d_max = N, G&S
%       Table 6), 'upOnly' (only upswings) or 'total' (N rights in total,
%       shared by upswing and downswing, one per day: payoff |S - K|);
%    exercise days: prm.exerciseCalendar = 'calendar' (30 days, weekends
%       without new information) or 'business' (weekdays only);
%    volume per exercise: prm.Q * prm.hoursPerDay MWh (1 MWh by default;
%       24 hours of base-load with Q = 1 MW give 24 MWh per day);
%    discount rate prm.r, valuation date prm.t0 (set in Step 2).
%  The seasonal proxy of the 2027 curve is in Sec. 9.
%
%  INPUT : results/step3_pca.mat (sigma*, curve at t0)
%  OUTPUT: results/step5_swing.mat, results/figures/step5_*.png,
%          results/tables/step5_*.csv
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
    error('Step5:missingStep3', 'Run Step3_PCA.m first (%s not found).', s3file);
end
load(s3file, 'step3');

% ---------------- Parameters ---------------------------------------------
prm.t0       = step3.prm.t0;                  % valuation date, set in Step 2
prm.start    = datetime(2027, 11, 1);         % first delivery / exercise day
prm.stop     = datetime(2027, 11, 30);        % last delivery / exercise day
prm.exerciseCalendar = 'calendar';            % 'calendar' (every day) | 'business' (weekdays)
prm.Q        = 1;                             % quantity per exercise and per hour
prm.hoursPerDay = 1;                          % 1 -> Q MWh per exercise; 24 -> base-load day
prm.K        = 40;                            % strike, EUR/MWh
prm.N        = 15;                            % number of rights (project value)
prm.rightsMode = 'separate';                  % 'separate' (u_max = d_max = N) | 'upOnly' | 'total'
prm.r        = 0.02;                          % discount rate, as in Step 4
prm.seasonRefYear = 2026;                     % seasonal proxy: quarter/Cal shape of this year
prm.h0proxy  = 1;                             % volatility used for the current month (h = 0)
prm.Mtrain   = 1e5;                           % LSMC training paths
prm.Mprice   = 1e5;                           % LSMC pricing paths (independent)
prm.seedTrain = 1;
prm.seedPrice = 2;
prm.G        = 6001;                          % DP grid points (error ~0.005 EUR at N = 30, test T1)
prm.nGH      = 31;                            % DP quadrature nodes
prm.volMult  = [1 2 3];                       % sensitivity: within-month vol multiplier
prm = applyOverrides(prm, 'step5');           % no effect unless set by runRobustness.m
basisFun = @(s, F) [ones(size(s)), s / F, (s / F).^2, (s / F).^3];   % LSMC regressors

dt        = step3.dt;
H         = step3.H;
sigmaStar = step3.sigmaStar;                  % [48 x N] from Step 3
sigmaDE   = sigmaStar(1:H, :);                % German buckets F_M1..F_M24
Q = prm.Q * prm.hoursPerDay;  K = prm.K;      % Q = MWh per exercise
if ~any(strcmp(prm.rightsMode, {'separate', 'upOnly', 'total'}))
    error('Step5:rightsMode', 'Unknown rightsMode "%s".', prm.rightsMode);
end

fprintf('==================== STEP 5: SWING OPTION ====================\n');

%% 1. EXERCISE DAYS, FORWARD AND DISCOUNTING --------------------------------
% Power is delivered every calendar day: with prm.exerciseCalendar =
% 'calendar' the 30 days of November 2027 are all exercise dates;
% 'business' keeps only the weekdays. F(t0, t) is the forward of day t: with
% the step-wise monthly curve of Step 2 it is the November-2027 monthly
% forward for every day of the month (no intra-month shape).
exDays = (prm.start:prm.stop)';
switch prm.exerciseCalendar
    case 'calendar'
    case 'business'
        exDays = exDays(~isweekend(exDays));
    otherwise
        error('Step5:exerciseCalendar', 'Unknown exerciseCalendar "%s".', prm.exerciseCalendar);
end
D      = numel(exDays);
if prm.N > D
    error('Step5:N', 'N = %d is larger than the %d exercise days.', prm.N, D);
end
delivIdx = 12 * year(prm.start) + month(prm.start) - 1;
hNov   = find(step3.deliv0 == prm.start);     % bucket of Nov-2027 at t0 (h = 24)
F      = step3.F0(hNov, 1);                   % German forward, Nov-2027
DF     = exp(-prm.r * days(exDays - prm.t0)' / 365);   % [1 x D] payment at delivery
fprintf('Delivery period %s - %s: %d exercise days; F_DE(t0, Nov-2027) = %.2f EUR/MWh\n', ...
    char(prm.start, 'dd-MMM-yyyy'), char(prm.stop, 'dd-MMM-yyyy'), D, F);
fprintf('  (h = %d at t0, the last bucket of the calibrated horizon H = %d)\n', hNov, H);

%% 2. SPOT DYNAMICS (G&S Sec. 3.4, eq. 12) ----------------------------------
% Var[ln S(t)] accumulates the volatilities of the buckets crossed by the
% delivery month: F_M24 in Nov-2025, ..., F_M1 in Oct-2027, then the
% current month in Nov-2027 (proxy: F_M1). See spotVarianceSchedule.
[Vd, inc] = spotVarianceSchedule(sigmaDE, prm.t0, exDays, delivIdx, dt, prm.h0proxy);
% Variance accumulated up to 31-Oct-2027 (common to all the days of November).
[hPre, nPreDays] = bucketSchedule(prm.t0, prm.start - 1, delivIdx);
Vpre = sum(nPreDays .* sum(sigmaDE(hPre, :).^2, 2)) * dt;
nPre = sum(nPreDays);
sig0 = sqrt(sum(sigmaDE(prm.h0proxy, :).^2));
fprintf('Variance of ln S accumulated before November 2027: %.4f (average vol %.1f%% over %d trading days)\n', ...
    Vpre, 100 * sqrt(Vpre / (nPre * dt)), nPre);
fprintf('Within-month volatility (proxy F_M1): %.1f%%; Var[ln S] on the first day %.4f, on the last %.4f\n', ...
    100 * sig0, Vd(1), Vd(end));
fprintf('  -> %.0f%% of the variance of the last day is accumulated BEFORE the delivery month\n', ...
    100 * Vpre / Vd(end));
% Most of the uncertainty is the common level of the spot in November 2027,
% accumulated over two years; the days of the month differ only by the
% within-month shocks. (Section 9 explains why the timing flexibility is
% worth little here.)

%% 3. EUROPEAN OPTIONS ON EACH DAY, STRIPS AND STATIC BOUND -------------------
% European call/put on the spot of day d: Black with variance Vd(d) (G&S eq. 6).
callE = Q * blackPrice(F, K, Vd', DF, true);      % [1 x D]
putE  = Q * blackPrice(F, K, Vd', DF, false);
stripCall = sum(callE);
stripPut  = sum(putE);
% Static lower bound: committing today to exercise on the N days with the
% largest European values is a feasible strategy (exercising when the
% payoff is zero just gives zero), so its value bounds the swing from below.
lbStaticCall = cumsum(sort(callE, 'descend'));
lbStaticPut  = cumsum(sort(putE, 'descend'));
fprintf('\nEuropean options: call first day %.3f, last day %.3f; put first day %.3f, last day %.3f EUR\n', ...
    callE(1), callE(end), putE(1), putE(end));
fprintf('Strips (all %d days): calls %.3f, puts %.3f, total %.3f EUR\n', D, stripCall, stripPut, stripCall + stripPut);

%% 4. BENCHMARK: DYNAMIC PROGRAMMING (all N at once) -------------------------
tic;
dpCall = Q * swingDP(F, K, Vd, inc, DF', D, 'call', prm.G, prm.nGH);   % n = 0..D
dpPut  = Q * swingDP(F, K, Vd, inc, DF', D, 'put',  prm.G, prm.nGH);
fprintf('\nDynamic programming solved for N = 0..%d in %.1f s\n', D, toc);

%% 5. LONGSTAFF-SCHWARTZ MONTE CARLO (G&S Sec. 5.2) --------------------------
% 5.1 Training: regression of the marginal value of a right on a cubic
%     polynomial in S/F, backward over the 30 days, for n = 1..30 rights.
rng(prm.seedTrain);
Str = simulateSpotMonth(F, Vd, inc, prm.Mtrain, true);
bf  = @(s) basisFun(s, F);
tic;
[Bc, inCall] = swingLSMC(Str, Q * max(Str - K, 0), DF, D, bf);
[Bp, inPut]  = swingLSMC(Str, Q * max(K - Str, 0), DF, D, bf);
fprintf('LSMC training (%d paths, %d days, %d rights) in %.1f s\n', prm.Mtrain, D, D, toc);
% 5.2 Pricing: the rule is applied to INDEPENDENT paths (out-of-sample,
%     low-biased estimator) with the European strip as control variate.
rng(prm.seedPrice);
Spr = simulateSpotMonth(F, Vd, inc, prm.Mprice, true);
payC = Q * max(Spr - K, 0);
payP = Q * max(K - Spr, 0);
lsC = zeros(D, 4);  lsP = zeros(D, 4);           % [price, se, priceCV, seCV]
for n = 1:D
    [a, b, c, e] = swingPolicyValue(Spr, payC, DF, Bc, n, bf, stripCall);  lsC(n, :) = [a b c e];
    [a, b, c, e] = swingPolicyValue(Spr, payP, DF, Bp, n, bf, stripPut);   lsP(n, :) = [a b c e];
end

%% 6. PERFECT-FORESIGHT UPPER BOUND -------------------------------------------
% A holder who knew the whole path in advance would pick the N largest
% discounted payoffs: no exercise strategy can do better, so the average of
% this pathwise maximum is an upper bound (Monte Carlo estimate).
ubC = mean(cumsum(sort(payC .* DF, 2, 'descend'), 2), 1)';   % [D x 1], N = 1..D
ubP = mean(cumsum(sort(payP .* DF, 2, 'descend'), 2), 1)';

%% 7. TESTS (situations with a known answer, as suggested by the project) ------
fprintf('\n---------- Tests ----------\n');
% T1: N = D -> strip of Europeans (exact).
fprintf('T1 N = %d (all days), call: DP %.3f | LSMC %.3f +- %.3f | strip %.3f\n', ...
    D, dpCall(D + 1), lsC(D, 1), 1.96 * lsC(D, 2), stripCall);
fprintf('                     put : DP %.3f | LSMC %.3f +- %.3f | strip %.3f\n', ...
    dpPut(D + 1), lsP(D, 1), 1.96 * lsP(D, 2), stripPut);
% T2: N = 1 -> American (daily Bermudan): DP is accurate, LSMC must agree
%     (from below: feasible policy) and both must exceed the best European.
fprintf('T2 N = 1 (American), call: DP %.3f | LSMC(CV) %.3f +- %.3f | max European %.3f\n', ...
    dpCall(2), lsC(1, 3), 1.96 * lsC(1, 4), max(callE));
fprintf('                     put : DP %.3f | LSMC(CV) %.3f +- %.3f | max European %.3f\n', ...
    dpPut(2), lsP(1, 3), 1.96 * lsP(1, 4), max(putE));
% T3: simulated spot = martingale with the theoretical variances.
fprintf('T3 simulated spot: max |E[S_d]/F - 1| = %.4f; max |Var ln S_d - Vd| = %.4f (Vd(end) = %.4f)\n', ...
    max(abs(mean(Spr, 1) / F - 1)), max(abs(var(log(Spr / F), 0, 1)' - Vd)), Vd(end));
% T4: value increasing and concave in N (each extra right is worth less).
mvC = diff(dpCall);  mvP = diff(dpPut);
fprintf('T4 DP increasing in N: %d | concave (decreasing marginal value): %d\n', ...
    all(mvC > 0) && all(mvP > 0), all(diff(mvC) <= 1e-6) && all(diff(mvP) <= 1e-6));
% T5: the bounds of G&S Fig. 24 and the static/foresight bounds hold.
totDP = dpCall(2:end) + dpPut(2:end);
fprintf('T5 static LB <= DP <= foresight UB for all N: %d\n', ...
    all(lbStaticCall' + lbStaticPut' <= totDP + 1e-6) && all(totDP <= ubC + ubP + 3 * (lsC(:, 2) + lsP(:, 2))));
% T6: DP grid convergence. At N = D the exact value is the strip, so the
%     error of DP is known; it falls with the square of the grid step.
gridSizes = [1501 3001 prm.G 2 * prm.G - 1];
errStrip  = zeros(size(gridSizes));  dp15 = zeros(size(gridSizes));
for g = 1:numel(gridSizes)
    if gridSizes(g) == prm.G
        cG = dpCall;  pG = dpPut;
    else
        cG = Q * swingDP(F, K, Vd, inc, DF', D, 'call', gridSizes(g), prm.nGH);
        pG = Q * swingDP(F, K, Vd, inc, DF', D, 'put',  gridSizes(g), prm.nGH);
    end
    errStrip(g) = cG(D + 1) + pG(D + 1) - stripCall - stripPut;
    dp15(g)     = cG(prm.N + 1) + pG(prm.N + 1);
end
gridCheck = table(gridSizes', errStrip', dp15', 'VariableNames', {'G', 'ErrorStripN30', 'DP_N'});
fprintf('T6 DP grid convergence (error at N = %d against the strip; value at N = %d):\n', D, prm.N);
disp(gridCheck);
writetable(gridCheck, fullfile(tabDir, 'step5_grid_convergence.csv'));

%% 8. PRICE AS A FUNCTION OF N --------------------------------------------------
% Price of the contract in the rights mode prm.rightsMode:
%   'separate' -> upswing swing with N rights + downswing swing with N rights
%                 (exact decomposition, see the header);
%   'upOnly'   -> upswing side only;
%   'total'    -> N rights shared by the two sides, at most one per day: since
%                 the two payoffs are never positive together, this is a
%                 one-sided swing with payoff |S - K| (European value of one
%                 day = call + put).
switch prm.rightsMode
    case 'separate'
        priceStatic = lbStaticCall' + lbStaticPut';
        priceDP     = dpCall(2:end) + dpPut(2:end);
        priceLS     = lsC(:, 3) + lsP(:, 3);
        priceLSse   = sqrt(lsC(:, 4).^2 + lsP(:, 4).^2);
        priceIn     = inCall(2:end) + inPut(2:end);
        priceUB     = ubC + ubP;
        priceStrip  = stripCall + stripPut;
    case 'upOnly'
        priceStatic = lbStaticCall';
        priceDP     = dpCall(2:end);
        priceLS     = lsC(:, 3);
        priceLSse   = lsC(:, 4);
        priceIn     = inCall(2:end);
        priceUB     = ubC;
        priceStrip  = stripCall;
    case 'total'
        priceStatic = cumsum(sort(callE + putE, 'descend'))';
        dpAbs       = Q * swingDP(F, K, Vd, inc, DF', D, 'abs', prm.G, prm.nGH);
        priceDP     = dpAbs(2:end);
        [Ba, inAbs] = swingLSMC(Str, Q * abs(Str - K), DF, D, bf);
        payA        = Q * abs(Spr - K);
        lsA         = zeros(D, 4);
        for n = 1:D
            [a, b, c, e] = swingPolicyValue(Spr, payA, DF, Ba, n, bf, stripCall + stripPut);
            lsA(n, :) = [a b c e];
        end
        priceLS     = lsA(:, 3);
        priceLSse   = lsA(:, 4);
        priceIn     = inAbs(2:end);
        priceUB     = mean(cumsum(sort(payA .* DF, 2, 'descend'), 2), 1)';
        priceStrip  = stripCall + stripPut;
end
Nv = (1:D)';
resTab = table(Nv, priceStatic, priceDP, priceLS, priceLSse, priceIn, priceUB, ...
    dpCall(2:end), dpPut(2:end), 'VariableNames', {'N', 'StaticLB', 'DP', 'LSMC_CV', ...
    'LSMC_CV_se', 'LSMC_inSample', 'ForesightUB', 'DP_call', 'DP_put'});
fprintf('\nSwing price (EUR, Q = %g MWh) as a function of N (rights mode ''%s''):\n', Q, prm.rightsMode);
disp(resTab(intersect([1 5 10 15 20 25 30], Nv), :));
writetable(resTab, fullfile(tabDir, 'step5_price_vs_N.csv'));

fig = figure('Name', 'Swing price vs N', 'Position', [100 100 1100 450]);
subplot(1, 2, 1);
plot(Nv, priceDP, 'k-', 'LineWidth', 1.5); hold on; grid on;
errorbar(Nv(1:2:end), resTab.LSMC_CV(1:2:end), 1.96 * resTab.LSMC_CV_se(1:2:end), 'ro', 'MarkerSize', 4);
plot(Nv, resTab.StaticLB, 'b--', Nv, resTab.ForesightUB, 'm--');
yline(priceStrip, 'g-', 'strip of Europeans (UB)');
xlabel(sprintf('N (rights mode ''%s'')', prm.rightsMode)); ylabel('price (EUR)');
legend('DP benchmark', 'LSMC (95% CI)', 'static LB', 'perfect-foresight UB', 'Location', 'northwest');
title('Swing value vs number of rights (cf. G&S Fig. 24)');
subplot(1, 2, 2);
plot(Nv, mvC, 'b-o', 'MarkerSize', 3); hold on; grid on;
yline(mean(callE), 'b:', 'average European call');
yyaxis right; plot(Nv, mvP, 'r-s', 'MarkerSize', 3); ylabel('put side (EUR)');
yyaxis left; ylabel('call side (EUR)'); xlabel('n-th right');
title('Marginal value of the n-th right (DP)');
legend('call side', 'avg European call', 'put side', 'Location', 'best');
saveFigure(fig, figDir, 'step5_price_vs_N');

% Simulated spot paths (cf. G&S Fig. 20, 22).
fig = figure('Name', 'Spot paths', 'Position', [100 100 1100 420]);
subplot(1, 2, 1);
plot(exDays, Spr(1:30, :)', '-'); hold on; grid on;
plot(exDays, mean(Spr, 1), 'k-', 'LineWidth', 2); yline(K, 'r--', 'K');
ylabel('EUR/MWh'); title('Simulated German spot, November 2027 (30 paths, mean in black)');
subplot(1, 2, 2);
histogram(Spr(:, 1), 100, 'Normalization', 'pdf', 'EdgeColor', 'none'); hold on; grid on;
xline(K, 'r--', 'K'); xline(F, 'k-', 'F(t_0)');
xlabel(sprintf('S(%s)', char(exDays(1), 'dd-MMM-yyyy'))); title(sprintf('Distribution of the spot on day 1: P(S < K) = %.1f%%', ...
    100 * mean(Spr(:, 1) < K)));
saveFigure(fig, figDir, 'step5_spot_paths');

%% 9. VALUE OF THE FLEXIBILITY AND WITHIN-MONTH VOLATILITY --------------------
% Flexibility premium = swing value - value of the best static strategy
% (exercise on the N days with the largest European values, fixed today).
% Why it is small: under G&S eq. 12 the spot is a martingale. With r = 0
% the payoffs (S - K)^+ and (K - S)^+ are convex functions of a martingale,
% hence submartingales: each right is best kept as late as possible, the
% optimal policy is to exercise on the last N days whatever the path, and
% the swing EQUALS the static strip (premium exactly zero, checked below and
% in tests/testSwingMartingaleExact). With r > 0 discounting favours early
% exercise of a deep in-the-money right while convexity favours late
% exercise, so choosing path by path is worth a little: the whole premium
% comes from discounting. A larger within-month volatility raises all the
% European values (and the swing) but strengthens the convexity motive, so
% the premium does not grow. In this model exercise flexibility is
% therefore worth almost nothing: the spot has no mean reversion and no
% spikes, and the near-linear price in N is a feature of the model. The
% premium would matter with a mean-reverting spiky spot or with physical
% constraints (G&S Sec. 5.1).
fprintf('\nSensitivity to the within-month volatility (N = %d):\n', prm.N);
for k = 1:numel(prm.volMult)
    incK = inc;
    % only the November shocks: inc(1) also holds the variance accumulated up
    % to 31 October (Vpre), which is not scaled; the rest of inc(1) is November
    incK(1)     = Vpre + (inc(1) - Vpre) * prm.volMult(k)^2;
    incK(2:end) = inc(2:end) * prm.volMult(k)^2;
    VdK  = cumsum(incK);
    swK = swingValueDP(F, K, VdK, incK, DF', prm.N, prm.rightsMode, Q, prm.G, prm.nGH);
    stK = staticValue(Q * blackPrice(F, K, VdK', DF, true), Q * blackPrice(F, K, VdK', DF, false), ...
                      prm.N, prm.rightsMode);              % static strategy: N best European days
    fprintf('   vol x%d (%.0f%%): swing %.2f, static %.2f, flexibility premium %.2f EUR (%.2f%%)\n', ...
        prm.volMult(k), 100 * sig0 * prm.volMult(k), swK, stK, swK - stK, 100 * (swK - stK) / stK);
end

% Discount rate: price also with r = 0, where the premium must vanish.
swR0 = swingValueDP(F, K, Vd, inc, ones(D, 1), prm.N, prm.rightsMode, Q, prm.G, prm.nGH);
stR0 = staticValue(Q * blackPrice(F, K, Vd', ones(1, D), true), Q * blackPrice(F, K, Vd', ones(1, D), false), ...
                   prm.N, prm.rightsMode);
fprintf('Discount rate: N = %d, r = %.1f%%: %.2f EUR; r = 0: %.2f EUR (static %.2f, premium %.4f: zero up to the grid error)\n', ...
    prm.N, 100 * prm.r, priceDP(prm.N), swR0, stR0, swR0 - stR0);

% Seasonality of the 2027 curve (proxy). November 2027 is
% priced at t0 only by Cal-2027; as an order of magnitude it gets the Q4/Cal
% ratio of the 2026 curve (seasonalForward). Same variances: only F changes.
[Fseason, ratioSeason] = seasonalForward(step3.F0(:, 1), step3.deliv0, prm.start, prm.seasonRefYear);
priceSeason = swingValueDP(Fseason, K, Vd, inc, DF', prm.N, prm.rightsMode, Q, prm.G, prm.nGH);
fprintf('Seasonal proxy (Q%d/Cal ratio of %d = %.3f): F = %.2f, swing N = %d: %.2f EUR (flat curve %.2f)\n', ...
    quarter(prm.start), prm.seasonRefYear, ratioSeason, Fseason, prm.N, priceSeason, priceDP(prm.N));

% Meaning of N (header): price of N = prm.N in the three readings, with the
% static value and the flexibility premium of each.
modes = {'separate'; 'total'; 'upOnly'};
modeDP = zeros(3, 1);  modeStatic = zeros(3, 1);
for k = 1:3
    modeDP(k)     = swingValueDP(F, K, Vd, inc, DF', prm.N, modes{k}, Q, prm.G, prm.nGH);
    modeStatic(k) = staticValue(callE, putE, prm.N, modes{k});
end
modeTab = table(modes, modeDP, modeStatic, modeDP - modeStatic, ...
    'VariableNames', {'RightsMode', 'DP', 'StaticLB', 'Premium'});
fprintf('Meaning of N = %d (rights mode; the headline uses ''%s''):\n', prm.N, prm.rightsMode);
disp(modeTab);
writetable(modeTab, fullfile(tabDir, 'step5_rights_modes.csv'));

%% 10. SAVE AND SUMMARY -------------------------------------------------------------
step5.prm     = prm;
step5.exDays  = exDays;
step5.F       = F;
step5.Vd      = Vd;
step5.DF      = DF;
step5.callE   = callE;
step5.putE    = putE;
step5.dpCall  = dpCall;
step5.dpPut   = dpPut;
step5.lsCall  = lsC;
step5.lsPut   = lsP;
step5.results = resTab;
step5.seasonal = struct('F', Fseason, 'ratio', ratioSeason, 'price', priceSeason);
step5.basisFun = basisFun;                    % LSMC regressors, reused by the dual bound
step5.gridCheck = gridCheck;
step5.rightsModes = modeTab;
save(fullfile(resDir, 'step5_swing.mat'), 'step5');
fprintf('Saved results/step5_swing.mat\n');

n0 = prm.N;
fprintf('\n==================== STEP 5: SUMMARY ====================\n');
fprintf('Swing on the German spot, Nov-2027, Q = %g, K = %g, N = %d, rights mode ''%s'', %d exercise days:\n', ...
    Q, K, n0, prm.rightsMode, D);
fprintf('   DP benchmark : %.2f EUR (one side with %d rights: upswing %.2f, downswing %.2f)\n', ...
    priceDP(n0), n0, dpCall(n0 + 1), dpPut(n0 + 1));
fprintf('   LSMC (G&S)   : %.2f +- %.2f EUR (95%% CI, out-of-sample, control variate)\n', ...
    resTab.LSMC_CV(n0), 1.96 * resTab.LSMC_CV_se(n0));
fprintf('   bounds       : static %.2f <= price <= foresight %.2f; strip of all Europeans %.2f\n', ...
    resTab.StaticLB(n0), resTab.ForesightUB(n0), priceStrip);
fprintf('Tests: N = %d reproduces the European strip, N = 1 the American call + put.\n', D);
fprintf(['The value is almost linear in N and close to the static strategy (premium %.2f EUR):\n' ...
         'the spot is a martingale, so with r = 0 the static strip of the last N days is optimal\n' ...
         '(premium zero); the premium comes only from discounting. %.0f%% of the spot variance is\n' ...
         'common to all the days of the month (accumulated before November).\n'], ...
    priceDP(n0) - resTab.StaticLB(n0), 100 * Vpre / Vd(end));
fprintf('\nStep 5 completed.\n');

%% Local helpers ------------------------------------------------------------------
function v = swingValueDP(F, K, Vd, inc, DF, N, mode, Q, G, nGH)
%SWINGVALUEDP DP value of the swing with N rights in the given rights mode.
    switch mode
        case 'separate'
            up   = swingDP(F, K, Vd, inc, DF, N, 'call', G, nGH);
            down = swingDP(F, K, Vd, inc, DF, N, 'put',  G, nGH);
            v = Q * (up(N + 1) + down(N + 1));
        case 'upOnly'
            up = swingDP(F, K, Vd, inc, DF, N, 'call', G, nGH);
            v = Q * up(N + 1);
        case 'total'
            both = swingDP(F, K, Vd, inc, DF, N, 'abs', G, nGH);
            v = Q * both(N + 1);
    end
end

function v = staticValue(callE, putE, N, mode)
%STATICVALUE Best static strategy: exercise on the N days with the largest European values.
    switch mode
        case 'separate'
            v = sumLargest(callE, N) + sumLargest(putE, N);
        case 'upOnly'
            v = sumLargest(callE, N);
        case 'total'
            v = sumLargest(callE + putE, N);
    end
end

function s = sumLargest(x, N)
%SUMLARGEST Sum of the N largest elements of x.
    x = sort(x, 'descend');
    s = sum(x(1:N));
end
