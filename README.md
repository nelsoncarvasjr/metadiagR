# metadiagR

Meta-analysis of diagnostic test accuracy in R, based on the bivariate
generalized linear mixed model.

## Installation

```r
# install.packages("remotes")
remotes::install_github("nelsoncarvasjr/metadiagR")

# Optional, needed only for deeks_funnel()
install.packages("meta")
```

## Functions

| Function | Purpose |
|---|---|
| `meta_diag()` | Summary sensitivity, specificity, DOR, likelihood ratios and AUC |
| `plot_hsroc()` | HSROC curve with 95% confidence and prediction regions |
| `forest_DTA()` | Paired forest plot |
| `compare_ma_DTA()` | Comparison of two or more tests, paired or not |
| `metareg_DTA()` | Meta-regression with a continuous covariate, with plot |
| `plot_compare_hsroc()` | HSROC curves of several tests |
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

## Credits

The interface and the classic layout of `forest_DTA()` follow `Forest()`, from the
package [DTAplots](https://CRAN.R-project.org/package=DTAplots), by Ian Schiller
and Nandini Dendukuri (GPL >= 2).

## Data

- `gca_halo`: Nakajima et al. (2023), <https://doi.org/10.1186/s42358-023-00286-3>,
  licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
- `carotid`: Cassola et al. (2022), <https://doi.org/10.1002/14651858.CD013172.pub2>.
- `endometriosis`: Pereira et al. (2019), <https://doi.org/10.1016/j.jogc.2019.07.016>.

## License

GPL (>= 2)
