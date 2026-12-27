%% =========================================================================
%  EXTENSION - Dual upper bound of the swing (Meinshausen-Hambly, 2004)
%
%  Optional module on top of Steps 1-5: it changes no result of the steps.
%  It reads the results of Step 5, rebuilds the Longstaff-Schwartz rule with
%  the same seed and parameters, and computes on new independent paths an
%  upper bound of the swing for N = 1..D, twice: with the martingale and
%  policy of the LSMC regressions (what is available for a multi-factor
%  spot) and with those of the DP value function (close to the optimal
%  pair, available here because the spot is one-dimensional). Together with
%  the out-of-sample LSMC value of Step 5 (a lower bound) they bracket the price.
%
%  Run after main.m (main.m runs it when runExtension = true):
%      run('extension_dual_bound/runDualBound.m')
%  INPUT : results/step5_swing.mat
%  OUTPUT: results/dual_bound/dual_bounds.csv, results/dual_bound/dual_bound.mat
%  =========================================================================
clearvars; close all; clc;

moduleDir = fileparts(mfilename('fullpath'));
if isempty(moduleDir)
    moduleDir = pwd;
end
rootDir = fileparts(moduleDir);
addpath(fullfile(rootDir, 'functions'));
addpath(moduleDir);
resDir = projectFolders(rootDir);
outDir = fullfile(resDir, 'dual_bound');
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

s5file = fullfile(resDir, 'step5_swing.mat');
if ~exist(s5file, 'file')
    error('runDualBound:missingStep5', 'Run main.m first (%s not found).', s5file);
end
load(s5file, 'step5');
prm = step5.prm;
if strcmp(prm.rightsMode, 'total')
    error('runDualBound:rightsMode', 'The dual bound is implemented for rightsMode ''separate'' and ''upOnly'' only.');
end

% Parameters of the extension (those of the swing are read from step5.prm).
prmB.seedDual = 3;          % new seed: Step 5 uses seedTrain = 1 and seedPrice = 2
prmB.Mdual    = 2000;       % paths of the upper bound (MH use 20 paths with k = 50 inner samples)
prmB.nGH      = 64;         % Gauss-Hermite nodes of the one-step expectation

F  = step5.F;
K  = prm.K;
Q  = prm.Q * prm.hoursPerDay;
DF = step5.DF;
Vd = step5.Vd(:);
inc = [Vd(1); diff(Vd)];
D  = numel(Vd);
bf = @(s) step5.basisFun(s, F);          % same regressors as Step 5
payCall = @(s) Q * max(s - K, 0);
payPut  = @(s) Q * max(K - s, 0);

fprintf('==================== EXTENSION: DUAL UPPER BOUND OF THE SWING ====================\n');

% 1. Exercise rule of Step 5: same seed, same paths, same regressions.
rng(prm.seedTrain);
Str = simulateSpotMonth(F, Vd, inc, prm.Mtrain, true);
Bc = swingLSMC(Str, payCall(Str), DF, D, bf);
Bp = swingLSMC(Str, payPut(Str),  DF, D, bf);

% 2. Upper bound on new independent paths.
rng(prmB.seedDual);
Sdual = simulateSpotMonth(F, Vd, inc, prmB.Mdual, true);
tic;
[upCall, seUpCall] = swingDualUpperBound(Sdual, F, payCall, DF, Vd, lsmcContinuation(Bc, bf), D, prmB.nGH);
[upPut,  seUpPut]  = swingDualUpperBound(Sdual, F, payPut,  DF, Vd, lsmcContinuation(Bp, bf), D, prmB.nGH);
timeDual = toc;
fprintf('Dual upper bound (LSMC martingale) for N = 1..%d on %d paths in %.1f s\n', D, prmB.Mdual, timeDual);

% 2b. Same paths, martingale and policy from the DP value function of Step 5.
tic;
[~, gridCall] = swingDP(F, K, Vd, inc, DF', D, 'call', prm.G, prm.nGH);
[~, gridPut]  = swingDP(F, K, Vd, inc, DF', D, 'put',  prm.G, prm.nGH);
[upCallDP, seUpCallDP] = swingDualUpperBound(Sdual, F, payCall, DF, Vd, dpContinuation(gridCall, F, Q), D, prmB.nGH);
[upPutDP,  seUpPutDP]  = swingDualUpperBound(Sdual, F, payPut,  DF, Vd, dpContinuation(gridPut,  F, Q), D, prmB.nGH);
timeDualDP = toc;
fprintf('Dual upper bound (DP martingale) for N = 1..%d on %d paths in %.1f s\n', D, prmB.Mdual, timeDualDP);

% 3. Table: lower bound = value of the LSMC rule on the independent pricing
%    paths of Step 5, with the European strip as control variate. The
%    control variate has known mean, so the estimator stays an unbiased
%    estimate of the value of a feasible policy (hence a lower bound) and
%    has a smaller standard error than the plain average.
lowCall = step5.lsCall(:, 3);   seLowCall = step5.lsCall(:, 4);
lowPut  = step5.lsPut(:, 3);    seLowPut  = step5.lsPut(:, 4);
dpCall  = step5.dpCall(2:end);  dpPut = step5.dpPut(2:end);
if strcmp(prm.rightsMode, 'upOnly')
    lowPut = 0 * lowPut;  seLowPut = 0 * seLowPut;  dpPut = 0 * dpPut;
    upPut  = 0 * upPut;   seUpPut  = 0 * seUpPut;
    upPutDP = 0 * upPutDP;  seUpPutDP = 0 * seUpPutDP;
end
N          = (1:D)';
lowerBound = lowCall + lowPut;
seLow      = sqrt(seLowCall.^2 + seLowPut.^2);
upperBound = upCall + upPut;
seUp       = sqrt(seUpCall.^2 + seUpPut.^2);
upperDP    = upCallDP + upPutDP;
seUpDP     = sqrt(seUpCallDP.^2 + seUpPutDP.^2);
foresight  = step5.results.ForesightUB;
strip      = sum(step5.callE) + ~strcmp(prm.rightsMode, 'upOnly') * sum(step5.putE);
% All four are valid upper bounds. The first three are Monte Carlo
% estimates: their minimum is slightly biased low when two are close.
bestUpper  = min([upperBound, upperDP, foresight, strip * ones(D, 1)], [], 2);
dp         = dpCall(:) + dpPut(:);
gapPct     = 100 * (upperBound - lowerBound) ./ dp;     % LSMC dual bound - lower bound
gapBestPct = 100 * (bestUpper - lowerBound) ./ dp;      % best upper bound - lower bound
tab = table(N, dp, lowerBound, seLow, upperBound, seUp, upperDP, seUpDP, foresight, bestUpper, ...
    gapPct, gapBestPct, 'VariableNames', {'N', 'DP', 'Lower', 'seLower', 'Upper', 'seUpper', ...
    'UpperDP', 'seUpperDP', 'ForesightUB', 'BestUpper', 'GapPct', 'GapBestPct'});
writetable(tab, fullfile(outDir, 'dual_bounds.csv'));
disp(tab(intersect([1 5 10 15 20 25 28 30], N), :));
fprintf(['N = %d: lower %.2f (se %.2f) <= DP %.2f <= upper %.2f (se %.2f, LSMC martingale), ' ...
         '%.2f (se %.2f, DP martingale)\n'], prm.N, lowerBound(prm.N), seLow(prm.N), dp(prm.N), ...
    upperBound(prm.N), seUp(prm.N), upperDP(prm.N), seUpDP(prm.N));
fprintf('Gap with the LSMC dual bound %.2f%%, with the best upper bound %.2f%% of the price\n', ...
    gapPct(prm.N), gapBestPct(prm.N));
inside = lowerBound - 3 * seLow <= dp & dp <= upperBound + 3 * seUp;
fprintf('DP inside [lower - 3 se, upper + 3 se] for %d of %d values of N\n', sum(inside), D);
% With the DP pair the bound equals DP up to the grid error of DP itself
% (about 0.005 EUR at N = 30, Step 5 test T6), which is larger than its s.e.
fprintf('DP-martingale bound - DP: between %.4f and %.4f EUR (grid error of DP at N = %d: %.4f)\n', ...
    min(upperDP - dp), max(upperDP - dp), D, step5.gridCheck.ErrorStripN30(step5.gridCheck.G == prm.G));
fprintf('Perfect foresight is tighter than the dual bound for N >= %d\n', ...
    find(foresight < upperBound, 1));

dualBound.prm   = prmB;
dualBound.table = tab;
dualBound.time  = timeDual;
dualBound.timeDP = timeDualDP;
save(fullfile(outDir, 'dual_bound.mat'), 'dualBound');
