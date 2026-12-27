%% =========================================================================
%  MAIN - Asset management group exam (Computational Finance 2026-2027)
%  Group 03, Version A
%
%  Group 03: Arianna Gatta, Maria Rita Pertusini, Giulia Tala', Simone Zani
%
%  Requirements: MATLAB R2024b with the Financial Toolbox (Portfolio object)
%  and the Optimization Toolbox (fmincon). Running time: about 3 minutes
%  for the four exercises and the test suite.
%
%  Runs the exercises in order. Each exercise is a self-contained script
%  that reads the results of the previous ones from /results (.mat files),
%  so every exercise can also be run on its own once the previous ones have
%  been executed at least once (Exercise 4 needs only the workbook written
%  by Exercise 3). All the parameters of an exercise are collected in the
%  struct prm at its top, with the reason for each value.
%
%  Folder structure
%     main.m                       this file
%     Exercise1_MeanVariance.m     frontiers, GMV, Max Sharpe, mandate, resampling (1a-1c)
%     Exercise2_BlackLitterman.m   equilibrium prior, views, confidence, comparison (2a-2c)
%     Exercise3_RiskBased.m        GMV, MDP, ERC, correlation stress (3a-3c); writes
%                                  STATIC_WEIGHTS of the workbook
%     Exercise4_Strategy.m         dynamic strategy, backtest, sensitivity (4a-4c) and
%                                  the hidden out-of-sample switch (4d); writes
%                                  DYNAMIC_WEIGHTS
%     functions/                   reusable functions (the "library"), including the
%                                  course function computePerformanceMetrics.m
%     tests/                       test suite (runAllTests)
%     data/                        exam files (prices, mapping, reference weights, template)
%     results/                     .mat outputs, Group03_Weights.xlsx, figures/ and tables/
%
%  Note: every exercise starts with "clearvars", which also clears the
%  variables of this file. For this reason the project folder is made the
%  current folder, the exercises are called by name, and the flags are set
%  only after the last exercise.
%  =========================================================================

cd(fileparts(mfilename('fullpath')));

run('Exercise1_MeanVariance.m');
run('Exercise2_BlackLitterman.m');
run('Exercise3_RiskBased.m');
run('Exercise4_Strategy.m');

runTests = true;          % false -> skip the test suite
if runTests
    addpath(fullfile(pwd, 'tests'));
    runAllTests();
end
