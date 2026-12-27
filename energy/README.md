# Energy finance project B: DE/FR power, PCA calibration, chooser and swing

Computational Finance 2026-2027, Politecnico di Milano. Group 3: Giulia Talà, Simone Zani,
Arianna Gatta, Maria Rita Pertusini.

The report is `Energy_Finance_Report.pdf`. Reference model: M. Gardini, E. Santilli (2023), "A
Heath-Jarrow-Morton framework for energy markets: a pragmatic approach" (G&S in the code).

## Requirements

Base MATLAB, no toolboxes; run on MATLAB R2024b. Data in `data/power_DE_FR.csv`.

## How to run

- Whole project: run `main.m`. It runs Steps 1-5, the test suite (`runTests = true`) and the
  dual-bound extension with its tests (`runExtension = true`); with `runRobust = true` it also
  runs `runRobustness.m`.
- One step: run `StepK_*.m` after the previous steps have been run once (each step reads the
  `.mat` file of the previous one from `results/`).
- Tests only: `addpath('tests'); runAllTests`. The synthetic tests do not need the results; the
  tests on the real data are skipped if `results/` is empty.
- Alternative choices of the report (the table "From a literal implementation" of Sec. 10, FR M3, 22 business days): `runRobustness` after
  `main.m`. It reruns Steps 2-5 with the parameters changed through `applyOverrides`, in a
  temporary folder, and writes `results/tables/robustness.csv`. The scripts and the results
  of the main run are not modified.

## Structure

| file / folder | content |
|---|---|
| `main.m` | runs everything, in order |
| `Step1_DataAnalysis.m` | data cleaning and statistical analysis of the quoted products |
| `Step2_ForwardCurve.m` | daily monthly forward curve (G&S Sec. 4.1.1), fixed-delivery returns, statistics |
| `Step3_PCA.m` | q-day covariance, PCA, choice of the number of factors, sigma* |
| `Step4_ChooserOption.m` | chooser: bounds, Margrabe formula, Monte Carlo, sensitivities |
| `Step5_SwingOption.m` | swing: spot variance, DP benchmark, Longstaff-Schwartz, bounds, tests |
| `runRobustness.m` | reruns of Steps 2-5 under the alternative choices |
| `functions/` | the library: one task per function, each with a header |
| `tests/` | `runAllTests` and the automated tests |
| `extension_dual_bound/` | optional: dual upper bounds of the swing (Meinshausen-Hambly), with the martingale of the LSMC regressions and of the DP value function, and their tests |
| `results/` | `.mat` outputs of each step, `figures/` (PNG) and `tables/` (CSV) |

## Parameters

Each step collects its parameters in a `prm` struct at the top, with the reason for each value.
The ones that change the results:

- Step 2: `maxFillGap` (0: no filled prices in the returns), `t0FillGap`, `priceDate`
  (2025-11-04, the quotes known at t0), `t0` (valuation date 2025-11-05, read by Steps 3-5),
  `chooserDelivery` (April 2027, read by Steps 3-4), `residualReturns` ('cover' or 'residual'),
  `productSelection` ('list', 'window', 'sample') and `excludedProducts`.
- Step 3: `q` (horizon of the returns for the covariance, 5), `qList`, `projectPSD`, `varTarget` (0.95).
- Step 4: `T0` (expiry), `r`, `nRep`, `seasonRefYear`.
- Step 5: `rightsMode`, `exerciseCalendar`, `Q`, `hoursPerDay`, `K`, `N`, `r`, `seasonRefYear`.

## Interpretation choices

The project text leaves three points open; each is a parameter.

- Meaning of N in the swing: `rightsMode = 'separate'` (N upswing and N downswing rights, as in
  G&S Table 6; default), `'upOnly'`, or `'total'` (N rights in total, payoff |S - K|).
- Underlying of the chooser: the April-2027 monthly forward (`chooserDelivery`). A delivery
  period that is not one calendar month (e.g. 5 April - 4 May) would average two forwards; it is
  not implemented and stops with an error.
- Swing exercise days: `exerciseCalendar = 'calendar'` (30 days, default) or `'business'` (22 weekdays).

Other conventions: discount rate `r = 0.02` (continuous compounding) in Steps 4 and 5; volume
`Q * hoursPerDay` MWh per exercise (1 MWh by default, `hoursPerDay = 24` for a base-load day of
1 MW); time measured in trading days (dt = 1/252) for the diffusion and ACT/365 for discounting.
