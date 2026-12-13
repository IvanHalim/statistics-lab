# Implementation status

Version 1.1.0 was built, executed and checked locally on 6 December 2026.

| Component | Verified state |
|---|---|
| R core | 39 exported functions, with base R dependencies |
| Numerical inference | Shift-stable permutation statistic and tail comparisons, tested against independently enumerated integer assignments |
| Teaching material | 15 canonical lessons, 15 generated R scripts and 15 executed R notebooks. Five derivation walkthroughs and the crossover capstone expanded |
| Bayesian diagnostics | Classical split R-hat, batch-means ESS and mean MCSE, checked on IID draws, AR(1) sequences and the hierarchical example |
| Paired experiments | Smoke, reference and full executed. All 112,000 full-profile interval attempts accounted for |
| Latency | Original independent-device case and balanced two-period synthetic crossover, including paired means, marginal p95 and a device-allocation study |
| Tests | 96 package tests and 6 study-reporting checks passed |
| Notebook integrations | All 74 cells run in both fresh IRkernel and fresh batch processes |
| Reproduction and package | Independent numerical replays and successful `R CMD check --no-manual` |
| Delivery | Local ZIP with source, executed notebooks, results and SHA-256 manifest |

The browser UI, remote CI and LaTeX manual were outside the validation run.
The [improvement report](IMPROVEMENT_REPORT.md) records the statistical findings,
baseline differences and scope limits. The [validation report](VALIDATION_REPORT.md)
links to the execution receipts.
