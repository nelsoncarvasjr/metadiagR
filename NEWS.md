# metadiagR 0.2.0

* New `meta_diag_brms()`: Bayesian bivariate model, fitted with `brms`. By default the
  priors of sensitivity and specificity are uniform between 0 and 1. Works with
  `plot_hsroc()`, `plot_compare_hsroc()`, `forest_DTA()`, `forest_threshold()` and
  `test_consequences()`.
* New `posterior_prob()` and `plot()` method for Bayesian models: probability that
  sensitivity and specificity reach chosen values, with the shaded distributions.
* `plot_hsroc()` draws a Bayesian HSROC curve for these models, with posterior draws as
  transparent points or curves, and an optional credible band (`curve_ci = TRUE`).
* New `quadas_graph()`: traffic light and summary plots for QUADAS-2 and QUADAS-3, and new
  data set `gca_quadas`.
* New `forest_threshold()`: forest plot of false positives (or of other measures), as
  rates or as numbers of patients per 1000 for a given prevalence, with a threshold and the unfavourable zone shaded, to support the
  judgement of inconsistency and imprecision in GRADE.
* New `test_consequences()`: expected TP, FP, TN and FN in a cohort, with a test
  consequence graphic (in English or Portuguese).
* `forest_DTA()` is now credited only to the author of the original function.

# metadiagR 0.1.0

* First version: `meta_diag()`, `plot_hsroc()`, `forest_DTA()`,
  `compare_ma_DTA()`, `metareg_DTA()`, `plot_compare_hsroc()` and `deeks_funnel()`.
