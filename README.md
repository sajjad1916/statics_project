# statics_project

R re-implementation for the Statistics for Data Science project (Univ. of Pisa, A.Y. 2025/26).

Paper: Gawande, Reinhardt, Silva & Bearfield (2013), *Comparing Discrete Distributions: Survey Validation and Survey Experiments*, **Political Analysis** 21(1), 70–85.

## Contents

- `sds_project.R` — base R + `MASS` implementation of:
  - the two-sample chi-square test (Eq. 11) and the discrete Kolmogorov–Smirnov test (Wood & Altavela 1978; Eq. 7, 9, 14);
  - the Monte Carlo size & power study (Tables 1–2) and the Distribution Check Rules (Table 3);
  - reconstruction/verification of the application results (Tables 4, 5, 7) from the paper's printed empirical CDFs.

## Run

```sh
Rscript sds_project.R
```

Only dependency: `MASS` (ships with R). See the **PROJECT NOTES** section at the end of `sds_project.R` for what was done, how to run interactively, verified numbers, and findings.
