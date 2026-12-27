# Computational Finance 2026-2027: group exams

Politecnico di Milano. Group 03: Arianna Gatta, Maria Rita Pertusini, Giulia Talà, Simone Zani.

The repository holds the two group deliverables. Each folder is self-contained and is the
folder that gets zipped for the submission.

| folder | project | report | how to run |
|---|---|---|---|
| [`asset/`](asset/) | Asset management, Version A: mean-variance and resampling, Black-Litterman, risk-based allocations, dynamic BL momentum strategy | `asset/Group03_Report.pdf` | `main.m` (Financial and Optimization Toolboxes) |
| [`energy/`](energy/) | Energy finance, project B: DE/FR power, PCA calibration, chooser and swing options | `energy/Energy_Finance_Report.pdf` | `main.m` (base MATLAB) |

Both projects run on MATLAB R2024b and follow the same layout: a `main.m` driver, one script per
exercise or step, a `functions/` library, a `tests/` suite (`runAllTests`), the exam data in
`data/` and the generated outputs in `results/`. Details are in each folder's `README.md`.

## Asset project: what the history shows

The commits of `asset/` start from the group's original scripts and record the review step by
step, so each change can be read on its own:

1. the original scripts, report and weights;
2. fixes: paths independent of the current folder, price file headers, feasible fallbacks when
   `fmincon` fails, Exercise 4 weights kept within the 35% cap;
3. additions: input checks, the switch for the hidden out-of-sample data (4d), the statistics
   quoted in the report;
4. the restructure into one script per exercise and a function library, then the tests and the
   README (the weights workbook is identical, cell by cell, before and after);
5. the report rebuilt in the energy template, its references, and the generated results.

Development folders, backups and course material are kept locally and are not tracked.
