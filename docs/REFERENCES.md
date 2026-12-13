# References and attribution

The implementations and explanations are newly authored. These primary references
and official manuals identify the established methods; they are not bundled copies.
Live R manual links may describe a newer R release than the tested R 4.5.0 environment.

## Official R documentation

- [Student's t-test](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/t.test.html): reference behavior for Welch and mean inference.
- [Linear models](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/lm.html) and [prediction intervals](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/predict.lm.html).
- [Generalized linear models](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/glm.html): IRLS reference comparison and Poisson example.
- [Power for t tests](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/power.t.test.html): note the strict two-sided power option.
- [Multiplicity adjustment](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html): Holm, BH, BY, and their dependence conditions.
- [R distributions](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/Distributions.html).
- [PlantGrowth dataset](https://stat.ethz.ch/R-manual/R-devel/library/datasets/html/PlantGrowth.html).
- [IRkernel project](https://irkernel.github.io/): optional R/Jupyter integration.

## Method papers

- Wilson, E. B. (1927). Probable inference, the law of succession, and statistical inference.
  Journal of the American Statistical Association, 22, 209–212.
- Welch, B. L. (1947). The generalization of Student's problem when several different
  population variances are involved. Biometrika, 34, 28–35.
- Efron, B. (1979). Bootstrap methods: another look at the jackknife. Annals of Statistics, 7, 1–26.
- Efron, B. (1987). Better bootstrap confidence intervals. Journal of the American
  Statistical Association, 82, 171–185.
- Phipson, B. and Smyth, G. K. (2010). Permutation p-values should never be zero:
  calculating exact p-values when permutations are randomly drawn.
  Statistical Applications in Genetics and Molecular Biology, 9, Article 39.
- MacKinnon, J. G. and White, H. (1985). Some heteroskedasticity-consistent covariance
  matrix estimators with improved finite sample properties. Journal of Econometrics, 29, 305–325.
- Huber, P. J. (1964). Robust estimation of a location parameter. Annals of Mathematical Statistics, 35, 73–101.
- Holm, S. (1979). A simple sequentially rejective multiple test procedure.
  Scandinavian Journal of Statistics, 6, 65–70.
- Benjamini, Y. and Hochberg, Y. (1995). Controlling the false discovery rate:
  a practical and powerful approach to multiple testing. JRSS B, 57, 289–300.
- Benjamini, Y. and Yekutieli, D. (2001). The control of the false discovery rate
  in multiple testing under dependency. Annals of Statistics, 29, 1165–1188.
- Rubin, D. B. (1987). Multiple Imputation for Nonresponse in Surveys. Wiley.
- Barnard, J. and Rubin, D. B. (1999). Small-sample degrees of freedom with multiple
  imputation. Biometrika, 86, 948–955.
- Dvoretzky, A., Kiefer, J. and Wolfowitz, J. (1956). Asymptotic minimax character
  of the sample distribution function and of the classical multinomial estimator.
  Annals of Mathematical Statistics, 27, 642–669.
- Massart, P. (1990). The tight constant in the Dvoretzky–Kiefer–Wolfowitz inequality.
  Annals of Probability, 18, 1269–1283.
- Hotelling, H. (1931). The generalization of Student's ratio.
  Annals of Mathematical Statistics, 2, 360–378.
- Kaplan, E. L. and Meier, P. (1958). Nonparametric estimation from incomplete observations.
  Journal of the American Statistical Association, 53, 457–481.
- Gelman, A. and Rubin, D. B. (1992). Inference from iterative simulation using
  multiple sequences. Statistical Science, 7, 457–472. The lab's split diagnostic
  is a teaching variant; it does not implement all modern diagnostic refinements.

- Flegal, J. M. and Jones, G. L. (2010). Batch means and spectral variance estimators in Markov chain Monte Carlo. [Annals of Statistics](https://doi.org/10.1214/09-AOS735).
- Morris, T. P., White, I. R. and Crowther, M. J. (2019). Using simulation studies to evaluate statistical methods. [Statistics in Medicine](https://doi.org/10.1002/sim.8086).

## Original coursework

[IvanHalim/r-statistics](https://github.com/IvanHalim/r-statistics), observed revision
`166725cc3f60f7a01c1bc6b58682100dc7f3a21b`. Its organization informed the introductory
learning path. The new project does not redistribute its course PDFs or datasets.
