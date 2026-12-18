# ============================================================
# Title:  Build the bundled dataset `bfi_fnmm_results` (results of the
#         empirical illustration of the article) from the stored output
#         of the article's analysis script
# File:   data-raw/make_bfi_fnmm_results.R
# Author: HTYu
# Date:   2026-12-17
# ============================================================
# Source: R2V1_empirical_results_V01.rds, written by R2V1_empirical_V01.R
#         (fnmm 1.1.0; deposited at https://osf.io/54ayz/, folder analysis/).
# Usage:  Rscript data-raw/make_bfi_fnmm_results.R <path/to/R2V1_empirical_results_V01.rds>
# Output: data/bfi_fnmm_results.rda
# ============================================================

args <- commandArgs(trailingOnly = TRUE)
src  <- if (length(args)) args[1] else "R2V1_empirical_results_V01.rds"
RES  <- readRDS(src)

pd   <- RES$primary_detail
prof <- RES$fnmm2_path_table[, c("rho", "pi_L", "n_edges", "loglik", "pen_obj", "BIC",
                                 "ICL_BIC", "EBIC", "ARI_next", "n_LV_hard",
                                 "converged", "degenerate", "n_iter", "min_delta_obj",
                                 "start_type")]
rownames(prof) <- NULL
desc <- as.data.frame(RES$descriptives)[, c("n", "mean", "sd", "median", "min", "max",
                                            "skew", "kurtosis")]
desc <- data.frame(item = rownames(desc), desc, row.names = NULL)

bfi_fnmm_results <- list(
  settings = list(
    items = c("N1", "N2", "N3", "N4", "N5"), N = RES$N, J = RES$J,
    preprocessing = "complete cases of psych::bfi N1-N5; items standardized (z-scores)",
    rho_grid = RES$rho_grid, seed = RES$seed, n_starts_first = 10L, n_fresh = 2L,
    B = RES$boot$B, fnmm_version = "1.1.0", R_version = "4.3.3",
    script = "R2V1_empirical_V01.R (https://osf.io/54ayz/)"),
  descriptives = desc,
  cfa_fit_indices = RES$cfa_fit_indices,
  profile = prof,
  comparison = RES$comparison,
  ebic = RES$ebic_sensitivity,
  attribution = RES$attribution,
  edges = RES$edge_table,
  primary = list(
    rho = pd$rho, pi_L = pd$pi_L, mu = pd$mu,
    lambda = stats::setNames(pd$lambda, names(pd$mu)),
    psi = stats::setNames(pd$psi, names(pd$mu)),
    Omega = pd$Omega, pcor = pd$pcor, n_edges = pd$edges,
    loglik = RES$fnmm2_primary$loglik, BIC = RES$fnmm2_primary$BIC,
    ICL_BIC = RES$fnmm2_primary$ICL_BIC, n_params = RES$fnmm2_primary$n_params,
    n_LV = pd$n_LV, n_NET = pd$n_NET, H_bar = pd$Hbar_overall,
    H_bar_LV = pd$Hbar_LV, H_bar_NET = pd$Hbar_NET, n_iter = pd$n_iter),
  bootstrap = list(B = RES$boot$B, B_valid = RES$boot$B_valid,
                   se_pi_L = RES$boot$se_pi_L, ci_pi_L = RES$boot$ci_pi_L,
                   mean_boot_pi_L = RES$boot$mean_boot_pi,
                   boot_pi_L = RES$boot$boot_pi_L),
  welch = RES$welch
)
dimnames(bfi_fnmm_results$primary$Omega) <- dimnames(bfi_fnmm_results$primary$pcor)

dir.create("data", showWarnings = FALSE)
save(bfi_fnmm_results, file = "data/bfi_fnmm_results.rda", compress = "xz", version = 2)
cat("Saved data/bfi_fnmm_results.rda\n")
