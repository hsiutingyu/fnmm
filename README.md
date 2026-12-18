# fnmm: Factor-Network Mixture Models

<!-- badges: start -->
[![R-CMD-check](https://github.com/hsiutingyu/fnmm/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/hsiutingyu/fnmm/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

**fnmm** implements the Factor-Network Mixture Model (FNMM; Yu, 2026), a
finite mixture in which one subgroup of respondents has a one-factor
covariance structure and another subgroup has a sparse Gaussian graphical
model (network) structure. The mixing proportion and each respondent's
component membership are estimated from the data. In unrestricted form the
latent-variable and network accounts of psychological measurement cannot be
distinguished from cross-sectional data; the FNMM relaxes the assumption
that one structure holds for every respondent and asks how much of the
population each structure describes.

## Installation

``` r
# From CRAN (after acceptance)
install.packages("fnmm")

# Development version from GitHub
# install.packages("remotes")
remotes::install_github("hsiutingyu/fnmm", build_vignettes = TRUE)
```

## A first analysis

``` r
library(fnmm)
data(fnmm_sim)                          # 600 respondents, 9 items

# Penalty path with warm starts; penalty selected by BIC
path <- fnmm_rho_path(fnmm_sim, rho_grid = c(0.20, 0.10, 0.05, 0.02, 0.01),
                      n_starts_first = 5, n_fresh = 2, seed = 1)
path                                    # profile table and selected rho
fit <- path$fit_selected
summary(fit)                            # pi_L, loadings, edges, classification

fnmm_report(fit)                        # plain-language interpretation
plot_fnmm_structure(fit)                # factor | mixture | network figure
boot <- fnmm_boot_se(fit, fnmm_sim, B = 200, seed = 1)
```

Or in one call: `fit <- fnmm(fnmm_sim, seed = 1)`.

## Functions

| Task | Functions |
|---|---|
| Fit | `fnmm()`, `fnmm_fit()`, `fnmm_rho_path()`, `fnmm_rho_select()`, `fnmm_fit_typed()`, `fnmm_typed_path()` |
| Compare models | `fnmm_compare()`, `fnmm_select()`, `fnmm_ebic()`, `fnmm_attribute()`, `fit_cfa()`, `fit_ggm()` |
| Inference and diagnostics | `fnmm_boot_se()`, `fnmm_classify()`, `fnmm_entropy()`, `fnmm_iclbic()`, `fnmm_report()` |
| Simulate | `fnmm_simulate()`, `fnmm_demo()` |
| Tables | `fnmm_table_params()`, `fnmm_table_network()`, `fnmm_table_model()`, `fnmm_table_classification()` |
| Figures | `plot_fnmm_structure()`, `plot_fnmm_publication()`, `plot_fnmm_dashboard()`, `plot_fnmm_summary()`, `plot_fnmm_factor()`, `plot_fnmm_pcor_network()`, `plot_fnmm_network()`, `plot_fnmm_heatmap()`, `plot_fnmm_loadings()`, `plot_fnmm_loading_compare()`, `plot_fnmm_membership()`, `plot_fnmm_entropy()`, `plot_fnmm_convergence()`, `plot_fnmm_model_comparison()`, `plot_fnmm_rho_sensitivity()` |
| Pipelines | `fnmm_analyze()`, `fnmm_export()` |
| Data | `fnmm_sim`, `phq_sim`, `bfi_fnmm_results` |

## Vignettes

``` r
browseVignettes("fnmm")
```

1. *Getting started with fnmm*
2. *Penalty selection, model comparison, and diagnostics*
3. *Empirical illustration: BFI Neuroticism* (the analysis of the article)
4. *Figures for FNMM analyses*
5. *Simulating data and checking parameter recovery*

## The article

The empirical results of the article were computed with fnmm 1.1.0. Version
1.2.0 (the first CRAN release) has the same estimation code and adds the
remaining tools of the article's workflow (`fnmm_compare()`, `fnmm_ebic()`,
`fnmm_attribute()`). The analysis scripts, results, and the 1.1.0 sources
are deposited at the Open Science Framework: <https://osf.io/54ayz/>.

## Citation

``` r
citation("fnmm")
```

Yu, H.-T. (2026). Factor-network mixture model: Distinguishing latent factor
and network structures in psychological measurement. *Psychological
Methods* (conditionally accepted for publication).

## License

GPL (>= 3)
