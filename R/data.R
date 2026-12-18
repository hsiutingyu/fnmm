# ============================================================
# File:   data.R
# Author: H.-T. Yu
# Desc:   Roxygen documentation for bundled datasets.
# ============================================================

#' Synthetic Factor-Network Mixture Dataset
#'
#' A simulated dataset drawn from a known two-component Factor-Network Mixture
#' Model, provided for demonstrations and for validating parameter recovery.
#' Sixty percent of respondents were generated from a one-factor CFA structure
#' and forty percent from a sparse Gaussian graphical model; both components
#' were standardized to unit marginal variance so that they cannot be separated
#' by scale alone.
#'
#' @format A data frame with 600 rows and 9 numeric columns (`y1`--`y9`).
#'
#' @details
#' Data-generating parameters (the ground truth):
#' \describe{
#'   \item{`pi_L`}{0.60 (360 latent-variable respondents, 240 network).}
#'   \item{Factor loadings}{`y1`--`y9` =
#'     0.75, 0.70, 0.68, 0.72, 0.65, 0.78, 0.60, 0.71, 0.66.}
#'   \item{Residual variances}{`1 - loading^2`.}
#'   \item{Network edges (partial correlations)}{
#'     `y1-y2` = 0.30, `y2-y3` = 0.25, `y4-y5` = 0.35, `y5-y6` = 0.28,
#'     `y7-y8` = 0.30, `y1-y9` = -0.20, `y3-y7` = 0.22 (realized values after
#'     standardization differ slightly).}
#' }
#' The exact generation script is provided in `data-raw/make_data.R`.
#'
#' @seealso [fnmm()], [fnmm_fit()], [fnmm_simulate()]
#'
#' @examples
#' data(fnmm_sim)
#' dim(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' fit$pi_L
"fnmm_sim"


#' Synthetic PHQ-9-Style Factor-Network Mixture Dataset
#'
#' A larger simulated dataset modeled on the structure of a nine-item depression
#' scale (PHQ-9). It illustrates a realistic applied scenario in which one
#' subgroup of respondents is well described by a single common factor while
#' another subgroup exhibits direct, locally clustered symptom-to-symptom
#' associations (for example, among sleep, fatigue, and appetite items).
#'
#' @format A data frame with 1200 rows and 9 numeric columns (`phq1`--`phq9`).
#'   Column meanings (PHQ-9 symptom domains): `phq1` anhedonia, `phq2` depressed
#'   mood, `phq3` sleep, `phq4` fatigue, `phq5` appetite, `phq6` worthlessness,
#'   `phq7` concentration, `phq8` psychomotor, `phq9` suicidal ideation.
#'
#' @details
#' Data-generating parameters (the ground truth):
#' \describe{
#'   \item{`pi_L`}{0.60 (720 latent-variable respondents, 480 network).}
#'   \item{Factor loadings}{`phq1`--`phq9` =
#'     0.74, 0.78, 0.55, 0.62, 0.58, 0.80, 0.66, 0.52, 0.71.}
#'   \item{Network edges (partial correlations)}{a sleep/fatigue/appetite
#'     cluster (`phq3-phq4`, `phq3-phq5`, `phq4-phq5`), an
#'     anhedonia/mood link (`phq1-phq2`), and additional edges `phq6-phq9`,
#'     `phq7-phq8`, `phq2-phq6`.}
#' }
#' Values are continuous (Gaussian) and standardized; the dataset is intended
#' for methodological illustration rather than as real clinical data. The
#' generation script is provided in `data-raw/make_data.R`.
#'
#' @seealso [fnmm()], [fnmm_analyze()], [fnmm_select()]
#'
#' @examples
#' data(phq_sim)
#' dim(phq_sim)
"phq_sim"


#' Results of the Empirical Illustration of the Article (BFI Neuroticism)
#'
#' The stored results of the empirical illustration in Yu (2026): the
#' Factor-Network Mixture Model and its comparison models fitted to the five
#' Neuroticism items (N1 to N5) of the Big Five Inventory data in
#' \pkg{psych} (`psych::bfi`; complete cases, N = 2,694, items
#' standardized). The object lets the vignettes and users inspect and plot
#' every number of the article without rerunning the analysis (about 25
#' minutes with B = 1,000 bootstrap replications). The vignette "Empirical
#' illustration" shows the code that recomputes them with the current
#' package; the primary fit is recomputed there in a few seconds.
#'
#' @format A list with elements:
#' \describe{
#'   \item{`settings`}{Items, N, J, preprocessing, penalty grid
#'     (12 values from 0.30 to 0), seed (20261013), starts (10 at the first
#'     grid value, warm start plus 2 fresh starts afterwards), bootstrap
#'     replications (1,000), and the package and R versions used (fnmm
#'     1.1.0, R 4.3.3).}
#'   \item{`descriptives`}{Item descriptive statistics of the raw items.}
#'   \item{`cfa_fit_indices`}{Fit indices of the one-factor CFA.}
#'   \item{`profile`}{Penalty profile of the two-component FNMM (Table 5 of
#'     the article): one row per grid value with `pi_L`, `n_edges`,
#'     `loglik`, penalized objective, `BIC`, `ICL_BIC`, `EBIC` (gamma =
#'     0.5), adjusted Rand index with the next grid value, hard-assignment
#'     size of the factor component, and convergence audit.}
#'   \item{`comparison`}{The ten-model comparison (Table 4).}
#'   \item{`ebic`}{EBIC (gamma = 0.5) re-selection of every penalized model
#'     (Supplemental Table S5).}
#'   \item{`attribution`}{Component-level attribution of the unrestricted
#'     Gaussian mixtures with K = 2 and K = 3 (Table 6).}
#'   \item{`edges`}{Precision elements and partial correlations of the
#'     network component (Supplemental Table S3).}
#'   \item{`primary`}{The BIC-selected FNMM (rho = 0.01): mixing proportion,
#'     common mean, loadings, unique variances, precision and partial
#'     correlation matrices, information criteria, hard-assignment sizes,
#'     and posterior entropy (overall and by component).}
#'   \item{`bootstrap`}{Parametric bootstrap of the mixing proportion
#'     (B = 1,000): standard error, percentile interval, mean, and all
#'     replicates.}
#'   \item{`welch`}{Welch contrast of the sum score between the hard-assigned
#'     components.}
#' }
#'
#' @source Computed with `R2V1_empirical_V01.R` (fnmm 1.1.0); script and
#'   full output are deposited at \url{https://osf.io/54ayz/}. The build
#'   script is `data-raw/make_bfi_fnmm_results.R` in the package sources.
#'   The raw data are the `bfi` data of the \pkg{psych} package, collected
#'   in the Synthetic Aperture Personality Assessment project.
#'
#' @references
#' Yu, H.-T. (2026). Factor-network mixture model: Distinguishing latent
#' factor and network structures in psychological measurement.
#' \emph{Psychological Methods} (conditionally accepted).
#'
#' @seealso [fnmm_rho_path()], [fnmm_compare()], [fnmm_attribute()],
#'   [fnmm_ebic()], [fnmm_boot_se()]
#'
#' @examples
#' data(bfi_fnmm_results)
#' bfi_fnmm_results$primary$pi_L
#' bfi_fnmm_results$comparison[, c("model", "p_eff", "BIC", "dBIC")]
#' plot_fnmm_rho_sensitivity(bfi_fnmm_results$profile)
#' plot_fnmm_model_comparison(bfi_fnmm_results$comparison)
"bfi_fnmm_results"
