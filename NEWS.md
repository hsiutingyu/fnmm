# fnmm 1.2.0 (2026-12-17)

First CRAN release. The estimation code (`fnmm_fit()`, `fnmm_rho_path()`,
`fnmm_fit_typed()`, `fnmm_typed_path()`, `fit_cfa()`, `fit_ggm()`,
`fnmm_boot_se()`) is unchanged from version 1.1.0, the version used for the
article (Yu, 2026, *Psychological Methods*; replication materials at
<https://osf.io/54ayz/>): with the same data, settings, and seed it returns
the same estimates. The changes below add the remaining tools of the
article's empirical workflow to the package and prepare it for CRAN.

## New functions

* `fnmm_compare()`: the complete model comparison of the article (Table 4):
  one-factor CFA, GGM, two-component FNMM, factor mixture (F+F), network
  mixture (N+N), three-component FNMMs (F+N+N, F+F+N), and unrestricted
  Gaussian mixtures (K = 1 to 3), each penalized model tuned by its own BIC
  on the same grid, fitted in the order of the article's script so that the
  same seed reproduces the reported results.
* `fnmm_ebic()`: extended BIC for a fit, a penalty path (re-selection of the
  penalty, degenerate solutions excluded), a typed-mixture path, or a GGM
  selection table (Supplemental Table S5 of the article).
* `fnmm_attribute()`: component-level attribution of unrestricted mixture
  components (one-factor versus sparse network versus saturated, by BIC with
  the component's effective sample size; Table 6 of the article).
* New dataset `bfi_fnmm_results`: the stored results of the article's
  empirical illustration (BFI Neuroticism, N = 2,694), used by the vignettes.
* Print methods for penalty paths (`fnmm_rho_path()` now returns class
  `"fnmm_path"`), typed mixtures (`"fnmm_typed"`), typed-mixture paths
  (`"fnmm_typed_path"`), and comparisons (`"fnmm_comparison"`). The objects
  are lists as before; existing code that extracts their elements is
  unaffected.
* `plot_fnmm_model_comparison()` and `fnmm_table_model()` accept the result
  of `fnmm_compare()`; `plot_fnmm_rho_sensitivity()` accepts a path object.

## Bug fixes

* `fnmm_select()` (and therefore `fnmm_analyze()`) silently omitted the
  unrestricted Gaussian mixtures unless **mclust** was attached, because
  `mclust::Mclust()` evaluates a call to `mclustBIC()` in the caller's frame.
  **mclust** is now imported, so these rows are always computed. The
  article's results are unaffected (its script attached **mclust**).
* `print.fnmm()` counted network edges as exact nonzeros; it now reports
  `n_edges` (|omega| > 1e-8), the count used in all criteria.
* `plot.fnmm()` no longer passes unused arguments to `plot_fnmm_summary()`.
* `logLik()` methods now carry the `nobs` attribute, so `BIC(logLik(fit))`
  works.
* `plot_fnmm_convergence()` and the convergence panels of
  `plot_fnmm_summary()` and `plot_fnmm_dashboard()` now show the penalized
  log-likelihood, the objective that the algorithm maximizes and that is
  non-decreasing; the unpenalized log-likelihood (which may decrease when
  `rho > 0`) is drawn as a dashed line in `plot_fnmm_convergence()`.
* The mixing-proportion strip in the center of `plot_fnmm_structure()` and
  `plot_fnmm_publication()` was drawn with a fixed aspect ratio that made
  it a thin bar; it now fills the height of its panel.

## Interface changes

* `fnmm_boot_se()` gains `verbose` (default `TRUE`); `fnmm()`,
  `fnmm_analyze()`, and `fnmm_demo()` pass their own `verbose` to it.
* `fnmm_demo()` gains `plots` and `verbose`; its `seed` now defaults to
  `NULL` (no seed is set unless supplied).
* `fnmm_export()` reports through `message()` and writes the session
  information without `sink()`.
* `fnmm_analyze()` gains `figures` (default `TRUE`); `figures = FALSE` skips
  the creation of the figures. When **qgraph** is not installed its network
  figure falls back to `plot_fnmm_pcor_network()`.
* **mclust** moved from Suggests to Imports; **graphics**,
  **grDevices**, and **viridis** (unused) were removed.

## Documentation

* Every exported function has a runnable example (only the full ten-model
  comparison is in `\donttest{}`).
* Five vignettes: getting started; penalty selection, model comparison, and
  diagnostics; the empirical illustration of the article; figures; and
  simulation and parameter recovery.
* `citation("fnmm")` gives the article and the package (version taken from
  DESCRIPTION).
* Corrected documented defaults of `rho_grid` in `fnmm()` and
  `fnmm_analyze()`, and examples that passed `rho` to `fnmm_select()`
  (which takes `rho_grid`).

# fnmm 1.1.0 (2026-10-13)

Revision-2 release accompanying the second revision of the manuscript
(Psychological Methods, MET-2026-0678R1). Every change below answers a
reviewer comment on the estimation algorithm and the fairness of comparisons.

## Estimation objective and algorithm

* The estimator is now stated and implemented as a penalized maximum-likelihood
  estimator: `fnmm_fit()` maximizes `l(theta) - N * rho * sum_{j<k} |omega_jk|`
  by an expectation-conditional-maximization (ECM) algorithm. Convergence is
  judged on the penalized objective (`pen_obj`; absolute change below `tol`),
  the best start is chosen by the penalized objective, and the per-iteration
  trace (`obj_trace`) and its smallest one-step change (`min_delta_obj`) are
  returned as a monotonicity audit.
* Common mean (assumption A5): the mean vector is now estimated by a closed-form
  conditional-maximization step (precision-weighted mean) and both weighted
  moment matrices are computed about it. In 1.0.0 the network-component
  weighted covariance was centered on the component-weighted mean while the
  factor component was centered on the common mean; that inconsistency is
  removed. `mean = "fixed"` keeps the previous centering-only behaviour.
* Fixed-scale penalty: the graphical lasso is now called with penalty
  `rho * N / N_Net` on the posterior-weighted moment matrix, so that the penalty
  term of the objective is the same at every iteration. In 1.0.0 the penalty
  was applied at face value, which made the effective penalty weight vary with
  the component's effective sample size across iterations.
* Factor-component CM-step: the exact weighted one-factor maximum-likelihood
  solution is now computed directly by profile likelihood (closed-form loadings
  given the unique variances; L-BFGS-B over log unique variances with an
  analytic gradient; Joreskog, 1967). It agrees with lavaan to about 1e-6 and
  is roughly ten times faster. `lv_method = "lavaan"` is retained
  (now with `sample.cov.rescale = FALSE`, which 1.0.0 did not set).
* `rho = 0` is allowed (unpenalized, saturated network component).
* The graphical lasso is run to a tight tolerance (`thr = 1e-8`) and, as a
  generalized-EM safeguard against the numerical inexactness of coordinate
  descent, a block update that would not increase its block of the penalized
  Q-function is rejected in favour of the previous value (factor and network
  blocks alike), so the penalized objective is non-decreasing exactly.
* Degenerate (spurious) solutions, in which a component collapses onto
  respondents with identical responses on an item so that an implied item
  variance vanishes (unbounded likelihood), are detected (`var_floor`, default
  0.1% of the pooled item variance; also a numerically singular weighted moment
  matrix) and flagged (`degenerate`, `min_var_ratio`). A degenerate start is
  retained only when no non-degenerate start exists.

## Penalty selection and model comparison

* New `fnmm_rho_path()`: penalty path from the largest to the smallest grid
  value with warm starts plus fresh random starts, BIC selection among
  non-degenerate fits, boundary flag, and the full profile including the
  adjusted Rand index between adjacent partitions. `fnmm_rho_select()` wraps
  it; the default grid now reaches 0.01.
* `fit_ggm(rho = NULL)` selects the penalty by the GGM's own BIC over
  `rho_grid`; `fnmm_select()` tunes every penalized model separately on the
  same grid.
* Uniform parameter counting: the J mean parameters are counted for every
  common-mean model (`count_mean = TRUE` in `fit_cfa()` and `fit_ggm()`;
  always in `fnmm_fit()` when the mean is estimated), the precision diagonal
  is counted, and edges are counted as `|omega_jk| > 1e-8`.
* New `fnmm_fit_typed()` and `fnmm_typed_path()`: K-component typed structure
  mixtures (any composition of factor-type and network-type components) with
  the K-component common-mean step and per-component rescaled penalties.
* `fnmm_boot_se()` generates from the fitted common mean, warm-starts every
  bootstrap fit at the fitted solution, and uses the full convergence settings.

# fnmm 1.0.0

First public release of **fnmm**, an R package for Factor-Network Mixture
Models (FNMM).

## Bootstrap: no label alignment for typed components

* `fnmm_boot_se()` no longer replaces a bootstrap estimate `pi_b` by
  `1 - pi_b` when the latter is closer to the fitted value. The two components
  are of different types (one-factor versus network), so the likelihood has no
  label-switching symmetry and an estimate on the wrong side is a structural
  inversion, not a relabeling. `pi_b` is now recorded as estimated. In the BFI
  illustration of the manuscript the alignment never triggered (all 1,000
  replicates identical and below 0.5), so the published standard error and
  interval are unchanged.

## New features

* `fnmm()` -- beginner-friendly one-call interface with automatic
  BIC-based regularization (rho) selection and a plain-language report.
* `fnmm_fit()` -- multi-start EM estimator for the two-component
  factor-versus-network mixture.
* `fnmm_simulate()` -- general-purpose data generation from a known FNMM
  for Monte Carlo studies and teaching.
* `fnmm_report()` -- plain-language interpretation of a fitted model for
  applied researchers.
* `fnmm_analyze()` -- full pipeline (selection, fit, bootstrap,
  classification, figures, tables, export).
* Baselines `fit_cfa()` and `fit_ggm()`; model comparison via
  `fnmm_select()` and `fnmm_rho_select()`.
* Inference: `fnmm_boot_se()`, `fnmm_classify()`, `fnmm_entropy()`,
  `fnmm_iclbic()`.
* Manuscript-ready tables: `fnmm_table_params()`, `fnmm_table_network()`,
  `fnmm_table_model()`, `fnmm_table_classification()`.
* Visualization: `plot_fnmm_structure()`, `plot_fnmm_publication()`,
  `plot_fnmm_summary()`, `plot_fnmm_dashboard()`, `plot_fnmm_factor()`,
  `plot_fnmm_pcor_network()`, `plot_fnmm_network()` (qgraph),
  `plot_fnmm_heatmap()`, `plot_fnmm_loadings()`,
  `plot_fnmm_loading_compare()`, `plot_fnmm_membership()`,
  `plot_fnmm_entropy()`, `plot_fnmm_convergence()`,
  `plot_fnmm_model_comparison()`, `plot_fnmm_rho_sensitivity()`.
* Bundled datasets `fnmm_sim` and `phq_sim`.

## Improvements over the development prototype

* The latent-variable (CFA) M-step now fits a one-factor model to the
  posterior-weighted covariance via lavaan's `sample.cov` / `sample.nobs`
  interface. The prototype passed a non-existent `case.weights` argument to
  `lavaan::cfa()`, which silently failed into an eigenvalue fallback on every
  iteration; the M-step is now the exact weighted-ML update.
* Corrected the sign of the ICL-BIC entropy term. The prototype computed
  `BIC + 2 * sum(gamma * log gamma)`, which subtracts the classification
  entropy and therefore rewarded overlapping mixtures. ICL-BIC is now
  `BIC + 2 * EN` with `EN >= 0`, so it correctly penalizes poorly separated
  components.
* New ggplot2-only component plots remove the hard dependency on `qgraph`
  for routine network visualization.
