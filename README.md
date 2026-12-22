# metadiagR

Meta-analysis of diagnostic test accuracy in R, based on the bivariate
generalized linear mixed model.

## Installation

```r
# install.packages("remotes")
remotes::install_github("nelsoncarvasjr/metadiagR")

# Optional
install.packages("meta")   # for deeks_funnel()
install.packages("brms")   # for meta_diag_brms(); needs a C++ toolchain
```

## Functions

| Function | Purpose |
|---|---|
| `meta_diag()` | Summary sensitivity, specificity, DOR, likelihood ratios and AUC |
| `plot_hsroc()` | HSROC curve with 95% confidence and prediction regions |
| `meta_diag_brms()` | The same model in a Bayesian framework |
| `posterior_prob()` | Probability that accuracy reaches chosen values (Bayesian) |
| `forest_DTA()` | Paired forest plot |
| `forest_threshold()` | Forest plot with a threshold and shaded zone, for GRADE judgements |
| `test_consequences()` | Expected TP, FP, TN and FN in 1000 people, with graphic |
| `compare_ma_DTA()` | Comparison of two or more tests, paired or not |
| `metareg_DTA()` | Meta-regression with a continuous covariate, with plot |
| `plot_compare_hsroc()` | HSROC curves of several tests |
| `quadas_graph()` | Risk of bias plots for QUADAS-2 and QUADAS-3 |
| `deeks_funnel()` | Deeks' funnel plot asymmetry test |

## Example

The package has three data sets from published reviews: `gca_halo` (Doppler
ultrasound for giant cell arteritis), `carotid` (duplex ultrasound for carotid
stenosis) and `endometriosis` (transvaginal sonography and magnetic resonance
imaging in the same studies). See `?gca_halo`, `?carotid` and `?endometriosis`.

```r
library(metadiagR)

m <- meta_diag(gca_halo, "TP", "FP", "FN", "TN")
m$prob_sesp

forest_DTA(gca_halo, study = gca_halo$Study, summary = m, style = "revman")
plot_hsroc(m, fill_95_region = TRUE)
```

![Forest plot](man/figures/forest.png)

![HSROC plot](man/figures/hsroc.png)

Comparison of tests evaluated in the same studies:

```r
res <- compare_ma_DTA(endometriosis, "TP", "FP", "FN", "TN",
                      Test = "Test", study = "Study")
res$ci_tests
res$diff_tests
```

Meta-regression with a continuous covariate:

```r
r <- metareg_DTA(gca_halo, "TP", "FP", "FN", "TN", covariate = "Year", unit = 10)
r
plot(r)
```

![Meta-regression](man/figures/metareg.png)

Forest plot of the false positives in 1000 people tested, assuming a prevalence of 40%
and at most 60 false positives acceptable. The shaded zone is the unfavourable one:

```r
forest_threshold(m, threshold = 60, prevalence = 0.40)

# As a rate
forest_threshold(m, threshold = 0.10)

# Sensitivity and false positive rate side by side
forest_threshold(m, threshold = c(0.70, 0.10))
```

![Forest plot with thresholds](man/figures/threshold.png)

Consequences of testing 1000 people:

```r
r <- test_consequences(
  m, prevalence = 0.40,
  test = "Doppler ultrasound", condition = "giant cell arteritis",
  population = "patients", setting = "rheumatology clinic",
  implications = c(TP = "Start appropriate treatment",
                   FP = "Unnecessary treatment and its adverse effects",
                   TN = "Avoid unnecessary treatment",
                   FN = "Delayed treatment, with risk of visual loss"))
r
plot(r)
```

![Test consequence graphic](man/figures/consequences.png)

Bayesian model:

```r
b <- meta_diag_brms(gca_halo, "TP", "FP", "FN", "TN",
                    prior_sens = "logistic(0, 1)", prior_spec = "logistic(0, 1)",
                    prior_sd_sens = "normal(0, 1)", prior_sd_spec = "normal(0, 1)",
                    prior_rho = "lkj(2)",
                    chains = 4, iter = 4000, warmup = 1000, seed = 2026)
b

# Probability of sensitivity >= 0.70 and specificity >= 0.90
posterior_prob(b, sens = 0.70, spec = 0.90)
plot(b, threshold = c(0.70, 0.90))

# Bayesian HSROC plot, with 1000 posterior draws of each type
plot_hsroc(b)
```

![Posterior distributions](man/figures/posterior.png)

![HSROC plot with posterior draws](man/figures/hsroc_draws.png)

Risk of bias and applicability (QUADAS-2 or QUADAS-3):

```r
quadas_graph(gca_quadas)                      # each study
quadas_graph(gca_quadas, graph = "summary")   # percentages by domain
```

![QUADAS-2 plot](man/figures/quadas.png)

![QUADAS-2 summary plot](man/figures/quadas_summary.png)

## Credits

The interface and the classic layout of `forest_DTA()` follow `Forest()`, from the
package [DTAplots](https://CRAN.R-project.org/package=DTAplots), by Ian Schiller
and Nandini Dendukuri (GPL >= 2).

## Data

- `gca_halo` and `gca_quadas`: Nakajima et al. (2023), <https://doi.org/10.1186/s42358-023-00286-3>,
  licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- `carotid`: Cassola et al. (2022), <https://doi.org/10.1002/14651858.CD013172.pub2>.
- `endometriosis`: Pereira et al. (2019), <https://doi.org/10.1016/j.jogc.2019.07.016>.

## License

GPL (>= 2)
