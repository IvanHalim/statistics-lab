# Local validation of Statistics Lab 1.1.0

On 6 December 2026, the final sources passed 96 package tests and six additional
study-reporting tests. The baseline at commit `046498a6b4103aa1c602a2db8fefb2e90f8cf127`
had 78 passing tests. The baseline was executed again before comparing outcomes.
[Baseline, changes and findings](IMPROVEMENT_REPORT.md)

| Check | Local outcome | Evidence |
|---|---|---|
| Package tests and input contracts | 96 passed, 0 failed | [Test output](reports/test-results.txt) |
| Reporting tests | 6 passed, including zero-success groups and paired MCSE | [Study tests](reports/study-tests.txt) |
| Dependency isolation | Both suites passed with only the 14 base-priority R packages available | [Environment and summary](reports/validation_summary.json) |
| Source consistency | Exact narrative, code cell and generated script match for 15 lessons | `python3 scripts/build_notebooks.py --check` |
| Plain R lesson execution | All 15 scripts passed in separate vanilla processes | [Script receipts](reports/plain_r_execution.json) |
| Kernel execution | 15 fresh IRkernel processes, 74 cells, real saved text and plots | [Kernel receipts](reports/notebook_execution.json) |
| Batch execution | 15 fresh Rscript processes, same 74 cells, in a separate source copy | [Batch receipts](reports/notebook_batch_execution.json) |
| Notebook file checks | Both sets passed nbformat validation. Execution counters were consecutive and no stored output was an exception. All 29 delivered PNGs decoded with white backgrounds. | [Delivered notebooks](notebooks/) |
| Experiment execution | Smoke 672 attempts, reference 22,400, full 112,000 | [Study guide](docs/EXPERIMENTS.md) |
| Published performance | Recomputed counts, returned-interval bias, RMSE, coverage and width from every saved attempt in all three profiles | `Rscript --vanilla scripts/check_study_results.R <directory>` |
| Numerical regeneration | Six baseline products matched between local baseline runs. Ten release products and all seven reference study files matched independent reruns. | [File comparisons](reports/reproduction-log.txt) |
| Package build and check | `R CMD build` succeeded and `R CMD check --no-manual` returned status OK | [Package check](reports/package-check.txt) |
| Distribution | ZIP CRC and archived contents checked against the working files. Each source member has a SHA-256 entry. | [Manifest](MANIFEST.sha256) |

## Execution environment

R 4.5.3, OpenBLAS/LAPACK 3.12.0, arm64 macOS Ventura 13.4. A temporary
conda-forge prefix supplied R and the optional notebook packages. To check the
core, a separate temporary R home exposed only packages with `Priority: base`.
Its only library path was that isolated library. We launched the R executable
with `--vanilla --slave`, asserted that every installed package had base priority,
and sourced both suites. The loaded namespaces were base, compiler, datasets,
grDevices, graphics, methods, stats, tools and utils. [R session](reports/session-info.txt)

Notebook tooling used Python 3.12.16, nbclient 0.11.0, nbformat 5.11.1, IRkernel
1.3.2, jsonlite 2.0.0 and evaluate 1.0.5. A first kernel launch failed when
the sandbox denied binding a loopback port. Local loopback permission allowed
nbclient to complete all 15 notebooks through the Jupyter messaging protocol.
The batch copy independently executed and captured the R code through evaluate.
It can retain several snapshots of an incrementally drawn plot. The delivered
files use finalized IRkernel figures. A browser frontend, hosted workflow run
and PDF manual build were outside these checks. [Python versions](reports/python-validation-versions.json)

## Reproduce the checks

```sh
Rscript --vanilla tests/run_tests.R
Rscript --vanilla scripts/test_studies.R
Rscript --vanilla scripts/regenerate_results.R
Rscript --vanilla scripts/run_experiments.R smoke
Rscript --vanilla scripts/check_study_results.R reports/studies/smoke
python3 scripts/execute_examples.py
python3 scripts/build_notebooks.py --check
python3 scripts/execute_notebooks.py --batch
python3 scripts/execute_notebooks.py
python3 scripts/build_notebooks.py --check
R CMD build .
R CMD check --no-manual statslab_1.1.0.tar.gz
```

Use `reference` or `full` in the two study commands for the larger budgets.
Notebook execution replaces outputs, and the most recent run writes
`reports/notebook_execution.json`. For the two validation receipts above,
the batch run took place in a separate directory. The source ZIP excludes
package tarballs, check trees, runtime environments and caches.
[Reproducibility instructions](docs/REPRODUCIBILITY.md)
