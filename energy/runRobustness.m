function tab = runRobustness()
%RUNROBUSTNESS Rerun Steps 2-5 under the alternative choices discussed in the report.
%
%   tab = runRobustness()
%
%   Run after main.m (it needs results/step1_cleanData.mat and
%   results/step3_pca.mat). Each variant changes a few parameters of the
%   steps through applyOverrides, without editing the scripts, and writes
%   all its outputs to a temporary folder (projectFolders), so the results
%   of the main run are never touched. The defaults are restored at the end,
%   also if a variant fails.
%
%   Variants
%     literal   literal implementation of G&S: products chosen on the whole
%               sample ('sample'), residual returns of the implied months,
%               gaps of up to 5 days filled, daily covariance (q = 1)
%     C1        + covariance of overlapping 5-day returns / 5
%     C2        + products chosen on the calibration window ('list')
%     C3        + 'cover' returns for the implied months
%     final     + no filling (= the defaults: must reproduce the main run)
%     FR_M3     final model with the automatic 'window' rule, which keeps FR M3
%     business  swing exercised on the 22 business days of November 2027
%               (Step 5 only, on the main calibration)
%   The Monte Carlo parts of Steps 4-5 run with fewer paths (they are not
%   used here): every number of the table is a closed form (Margrabe) or
%   the DP benchmark, which do not depend on the simulations.
%
%   Output: tab, also written to results/tables/robustness.csv, with the
%   number of factors for 95% of the variance, the chooser price with that
%   N and with all the factors, and the swing (DP) with N = 15.

    rootDir = fileparts(mfilename('fullpath'));
    addpath(fullfile(rootDir, 'functions'));
    mainRes = fullfile(rootDir, 'results');
    for f = {'step1_cleanData.mat', 'step3_pca.mat'}
        if ~exist(fullfile(mainRes, f{1}), 'file')
            error('runRobustness:missing', 'Run main.m first (%s not found).', f{1});
        end
    end

    lit  = struct('productSelection', 'sample', 'residualReturns', 'residual', 'maxFillGap', 5);
    fast4 = struct('nSimList', [1e3 1e4], 'nRep', 2);
    fast5 = struct('Mtrain', 2e4, 'Mprice', 2e4);
    v = {
      'literal',  'literal G&S (sample selection, residual returns, filling, q = 1)', ...
                  struct('step2', lit, 'step3', struct('q', 1)), 2
      'C1',       '+ 5-day covariance (C1)', struct('step2', lit), 2
      'C2',       '+ selection on the calibration window (C2)', ...
                  struct('step2', rmfield(lit, 'productSelection')), 2
      'C3',       '+ cover returns (C3)', struct('step2', struct('maxFillGap', 5)), 2
      'final',    '+ no filling (C4) = final model', struct(), 2
      'FR_M3',    'final model, FR M3 kept (automatic window rule)', ...
                  struct('step2', struct('productSelection', 'window')), 2
      'business', 'final model, swing on the 22 business days', ...
                  struct('step5', struct('exerciseCalendar', 'business')), 5
    };

    cleanup = onCleanup(@() restoreDefaults());
    nV = size(v, 1);
    N95 = NaN(nV, 1);  chooser = NaN(nV, 1);  chooserAll = NaN(nV, 1);  swing = NaN(nV, 1);
    for k = 1:nV
        name = v{k, 1};  ov = v{k, 3};  firstStep = v{k, 4};
        fprintf('\n#################### ROBUSTNESS: %s ####################\n', name);
        tmp = tempname;
        mkdir(tmp);
        copyfile(fullfile(mainRes, 'step1_cleanData.mat'), tmp);
        if firstStep > 3
            copyfile(fullfile(mainRes, 'step3_pca.mat'), tmp);
        end
        ov.step4 = fast4;
        if isfield(ov, 'step5')
            ov.step5 = mergeStructs(fast5, ov.step5);
        else
            ov.step5 = fast5;
        end
        setappdata(groot, 'energyOverrides', ov);
        setappdata(groot, 'energyResultsDir', tmp);
        steps = {'Step2_ForwardCurve.m', 'Step3_PCA.m', 'Step4_ChooserOption.m', 'Step5_SwingOption.m'};
        for s = firstStep:5
            runIsolated(fullfile(rootDir, steps{s - 1}));
        end
        S3 = load(fullfile(tmp, 'step3_pca.mat'), 'step3');
        S5 = load(fullfile(tmp, 'step5_swing.mat'), 'step5');
        N95(k) = S3.step3.N;
        swing(k) = S5.step5.results.DP(S5.step5.prm.N);
        if firstStep <= 4
            S4 = load(fullfile(tmp, 'step4_chooser.mat'), 'step4');
            chooser(k)    = S4.step4.priceExact;
            chooserAll(k) = S4.step4.sensN.Price(end);
        end
        rmdir(tmp, 's');
        restoreDefaults();
    end

    tab = table(v(:, 1), v(:, 2), N95, chooser, chooserAll, swing, 'VariableNames', ...
        {'Variant', 'Description', 'N95', 'Chooser', 'ChooserAllFactors', 'SwingDP_N15'});
    writetable(tab, fullfile(mainRes, 'tables', 'robustness.csv'));
    fprintf('\n==================== ROBUSTNESS: SUMMARY ====================\n');
    disp(tab);

    % The 'final' variant uses the defaults: it must reproduce the main run.
    M4 = load(fullfile(mainRes, 'step4_chooser.mat'), 'step4');
    M5 = load(fullfile(mainRes, 'step5_swing.mat'), 'step5');
    iF = strcmp(tab.Variant, 'final');
    fprintf('Check: final variant vs main run, chooser %.6f vs %.6f, swing %.6f vs %.6f\n', ...
        tab.Chooser(iF), M4.step4.priceExact, tab.SwingDP_N15(iF), M5.step5.results.DP(M5.step5.prm.N));
end

function runIsolated(file)
%RUNISOLATED Run a step script in its own workspace (its clearvars cannot touch the caller).
    run(file);
end

function restoreDefaults()
%RESTOREDEFAULTS Remove the overrides and the redirection of the results folder.
    if isappdata(groot, 'energyOverrides'),  rmappdata(groot, 'energyOverrides');  end
    if isappdata(groot, 'energyResultsDir'), rmappdata(groot, 'energyResultsDir'); end
end

function a = mergeStructs(a, b)
%MERGESTRUCTS Fields of b added to (or replacing those of) a.
    f = fieldnames(b);
    for k = 1:numel(f)
        a.(f{k}) = b.(f{k});
    end
end
