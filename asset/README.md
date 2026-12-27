# Asset management group exam: Group 03, Version A

Computational Finance 2026-2027, Politecnico di Milano. Group 03: Arianna Gatta,
Maria Rita Pertusini, Giulia Talà, Simone Zani.

The report is `Group03_Report.pdf`; the weights are in `Group03_Weights.xlsx`, the official
workbook of the submission. Running `main.m` writes the same workbook to `results/` (it is not
shipped there, to avoid two files with the same name).

## Requirements

MATLAB R2024b with the Financial Toolbox (`Portfolio` object) and the Optimization Toolbox
(`fmincon`). The exam files go in `data/` (`Exam_Asset_Prices.xlsx`, `Exam_Asset_Mapping.xlsx`,
`BL_Reference_Weights_A.xlsx`, `Weights_Template_Version_A.xlsx`); they are also found next to
the scripts or in `../data`.

## How to run

- Whole project: run `main.m`. It runs Exercises 1-4 and the test suite (`runTests = true`).
- One exercise: run `ExerciseK_*.m` after the previous exercises have been run once (each
  exercise reads the `.mat` file of the previous ones from `results/`; Exercise 4 needs only the
  workbook written by Exercise 3).
- Tests only: `addpath('tests'); runAllTests`. The synthetic tests do not need the results; the
  tests on the real results are skipped if `results/` is empty.
- Hidden out-of-sample follow-up (4d): put `Exam_Asset_Prices_HiddenOOS.xlsx` next to
  `Exam_Asset_Prices.xlsx`, set `prm.runHiddenOOS = true` in `Exercise4_Strategy.m` and run
  `main.m`. Methodology, parameters and constraints are unchanged: the hidden prices are
  appended, the 2010-2023 weights stay the same, the new monthly rows are added to
  `DYNAMIC_WEIGHTS` and the performance on the hidden period is printed and written to
  `results/tables/ex4_performance_oos.csv`.

## Structure

| file / folder | content |
|---|---|
| `main.m` | runs everything, in order |
| `Exercise1_MeanVariance.m` | 1a frontier, GMV and Max Sharpe; 1b mandate; 1c bootstrap resampling |
| `Exercise2_BlackLitterman.m` | 2a equilibrium prior, views and BL portfolio; 2b confidence; 2c comparison |
| `Exercise3_RiskBased.m` | 3a GMV, MDP and ERC; 3b frozen weights under stress; 3c re-optimisation; STATIC_WEIGHTS |
| `Exercise4_Strategy.m` | 4a-4c ERC prior, BL momentum views, risk bands, backtest, sensitivity; 4d switch; DYNAMIC_WEIGHTS |
| `functions/` | the library: one task per function, each with a header |
| `tests/` | `runAllTests` and the automated tests |
| `results/` | `.mat` outputs of each exercise, `figures/` (PNG) and `tables/` (CSV); `main.m` also writes the workbook here |

## Parameters

Each exercise collects its parameters in a `prm` struct at the top, with the reason for each
value. The ones set by the exam are marked as such; the choices of the group are:

- Exercise 1: `nFrontier` (100 points per frontier).
- Exercise 3: the `fmincon` options of the ERC and its starting points (Equal Weight, GMV, MDP,
  inverse volatility).
- Exercise 4: `lookbackMonths` (12), `minEquity` (0.25), `kappa` (0.10), `theta` (0.30),
  `marketRiskPremium` (0.05), `c` (1), `tau` (1/252), `signalCap` (2), and the sensitivity grids
  `kappaGrid`, `thetaGrid`.

## Conventions

Daily simple returns on the full series, assigned to their ending date; means and covariances
annualised with 252 days; `rf = 0`. Realised performance uses the course function
`computePerformanceMetrics` (CAGR, volatility x sqrt(252), Sharpe = CAGR / volatility, maximum
drawdown, Calmar). Exercises 1-3 hold the weights fixed over the Evaluation Period, without
costs; Exercise 4 rebalances monthly with costs of 10 bps x turnover.
