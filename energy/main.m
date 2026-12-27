%% =========================================================================
%  MAIN - Energy finance project B (Computational Finance 2026-2027)
%  "Multi-commodity curves, PCA calibration and pricing" - DE / FR power
%
%  Group 3: Giulia Tala', Simone Zani, Arianna Gatta, Maria Rita Pertusini
%
%  Requirements: base MATLAB, no toolboxes (statistical tests, quantiles and
%  the normal cdf are implemented in /functions). Run on MATLAB R2024b.
%  Running time: about 5 minutes for Steps 1-5, the test suites
%  and the dual-bound extension; runRobustness.m adds about 2 minutes.
%
%  Reference: M. Gardini, E. Santilli (2023), "A Heath-Jarrow-Morton
%  framework for energy markets: a pragmatic approach" (G&S in the comments).
%
%  Runs the project steps in order. Each step is a self-contained script
%  that reads the results of the previous step from /results (.mat files),
%  so every step can also be run on its own once the previous ones have
%  been executed at least once. All the parameters of a step are collected
%  in the struct prm at its top, with the reason for each value.
%
%  Folder structure
%     main.m                  this file
%     Step1_DataAnalysis.m    data cleaning and statistical analysis
%     Step2_ForwardCurve.m    monthly forward curve (G&S Sec. 4.1.1)
%     Step3_PCA.m             PCA calibration (sigma*)
%     Step4_ChooserOption.m   chooser option (bounds, Margrabe, Monte Carlo)
%     Step5_SwingOption.m     swing option on the German spot (LSMC, DP benchmark)
%     runRobustness.m         reruns Steps 2-5 under the alternative choices
%                             of the report (Sec. 6 and Sec. 10)
%     functions/              reusable functions (the "library")
%     tests/                  test suite (runAllTests)
%     extension_dual_bound/   optional: dual upper bound of the swing
%     data/power_DE_FR.csv    input data
%     results/                .mat outputs, figures/ and tables/
%
%  Note: every step starts with "clearvars", which also clears the variables
%  of this file. For this reason the project folder is made the current
%  folder, the steps are called by name, and the flags are set only after
%  the last step.
%  =========================================================================

cd(fileparts(mfilename('fullpath')));

run('Step1_DataAnalysis.m');
run('Step2_ForwardCurve.m');
run('Step3_PCA.m');
run('Step4_ChooserOption.m');
run('Step5_SwingOption.m');

runTests      = true;     % false -> skip the test suite
runExtension  = true;     % false -> skip the dual upper bound of the swing
runRobust     = false;    % true  -> also rerun Steps 2-5 under the alternative choices
if runTests
    addpath(fullfile(pwd, 'tests'));
    runAllTests();
end
if runRobust
    runRobustness();      % a function: it does not clear these flags
end
if runExtension           % last: the script starts with clearvars
    run(fullfile('extension_dual_bound', 'runDualBound.m'));
    addpath(fullfile(pwd, 'extension_dual_bound', 'tests'));
    runDualBoundTests();
end
