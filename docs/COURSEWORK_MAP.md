# From university coursework to Statistics Lab

Inspected upstream: https://github.com/IvanHalim/r-statistics

Observed revision: `166725cc3f60f7a01c1bc6b58682100dc7f3a21b` (master, inspected 2026-12-03).
The repository tree and its eight R scripts were inspected. The course PDFs and
datasets were not audited or copied. This map is a curriculum mapping, not a claim
of equivalence to every original exercise or a complete audit of the old course.

| Original folder | New starting point | Extension |
|---|---|---|
| 1. Discrete Probability Distributions | Lesson 01 | Explicit expectations, Monte Carlo accuracy, reproducible seeds |
| 2. Continuous Probability Distributions | Lessons 01–02 | Named Gamma rate/scale; likelihood, sufficiency and parameter inference |
| 3. One Variable Displays and Summary Statistics | Lessons 01, 10, 11 | Robust location, ECDF bands, smoothing choices |
| 4. Basic Z-procedures | Lessons 01, 03, 09 | CLT failure cases, coverage experiments, design and power |
| 5. Basic t-procedures | Lessons 03–04 | Welch inference, bootstrap and permutation assumptions |
| 6. Single Factor ANOVA and Tukey HSD | Lessons 03, 09 | ANOVA decomposition, simultaneous comparisons and multiplicity |
| 7. Proportion Tests and Procedures | Lessons 03, 07 | Wilson intervals and beta-binomial updating/prediction |
| 8. Bivariate Data Analysis | Lessons 05–06 | QR estimation, robust covariance, diagnostics and GLMs |
| 9. Multivariate Data Analysis | Lessons 05, 12 | Multiple regression and separate multivariate-response inference |

The original ninth topic uses multiple predictors in regression. That is distinct
from the multivariate mean-vector inference in new Lesson 12; the map makes this
distinction explicit.

The new scripts remove interactive file selection, implicit workspace variables,
and attached datasets. Examples are explicit about data inputs and assumptions.
Advanced additions (hierarchical Bayes, missing-data inference, survival) are new
material, not reconstructed original course content.

Suggested transition: keep the original repository intact, create statistics-lab
separately, and optionally add reciprocal README links when you publish it. No
repository has been modified by this project delivery.
