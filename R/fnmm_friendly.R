# ============================================================
# File:   fnmm_friendly.R
# Author: H.-T. Yu
# Desc:   Beginner-friendly single-call entry point.
# ============================================================

#' Fit a Factor-Network Mixture Model (Beginner-Friendly Interface)
#'
#' A streamlined, single-call entry point to the FNMM intended for applied
#' researchers. With default settings it (1) automatically selects the
#' graphical-lasso regularization parameter by the Bayesian information
#' criterion (BIC), (2) fits the two-component model with several random
#' restarts, and (3) attaches a plain-language interpretation, classification,
#' and entropy diagnostics to the returned object. The result is an object of
#' class `"fnmm"`, so every downstream function (`summary()`, the `plot_fnmm_*`
#' family, the `fnmm_table_*` family, [fnmm_report()]) works directly on it.
#'
#' @param data A numeric matrix or data frame (`N` x `J`) of item responses.
#'   Rows are respondents; columns are continuous (or quasi-continuous)
#'   indicators. Incomplete rows are removed with a message.
#' @param rho Either the string `"auto"` (default) to select the penalty by
#'   BIC over `rho_grid`, or a numeric scalar to fix it.
#' @param rho_grid Numeric vector of candidate penalties used when
#'   `rho = "auto"`. Default `c(0.30, 0.20, 0.15, 0.10, 0.05, 0.02, 0.01)`.
#' @param n_starts Integer. Number of EM random restarts for the main fit.
#'   Default `10`.
#' @param bootstrap Logical. Compute parametric bootstrap standard errors via
#'   [fnmm_boot_se()]? Default `FALSE`.
#' @param B Integer. Bootstrap replications when `bootstrap = TRUE`.
#'   Default `200`.
#' @param report Logical. Print a plain-language [fnmm_report()] after fitting?
#'   Default `TRUE`.
#' @param seed Optional integer random seed for reproducibility.
#' @param verbose Logical. Print progress. Default `TRUE`.
#'
#' @return An object of class `"fnmm"` (see [fnmm_fit()]) with three additional
#'   elements: `rho_table` (the BIC profile when `rho = "auto"`, else `NULL`),
#'   `boot` (bootstrap output or `NULL`), and `interpretation` (the
#'   `"fnmm_report"` object).
#'
#' @seealso [fnmm_fit()] for the low-level engine, [fnmm_analyze()] for the
#'   full reporting pipeline, [fnmm_report()] for interpretation,
#'   [fnmm_simulate()] for data generation.
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm(fnmm_sim, rho_grid = c(0.20, 0.10, 0.05), n_starts = 2,
#'             seed = 1, verbose = FALSE, report = FALSE)
#' fit$rho_table[, c("rho", "pi_L", "BIC")]
#' fit$interpretation
#' @export
fnmm <- function(data, rho = "auto",
                 rho_grid = c(0.30, 0.20, 0.15, 0.10, 0.05, 0.02, 0.01),
                 n_starts = 10, bootstrap = FALSE, B = 200,
                 report = TRUE, seed = NULL, verbose = TRUE) {
  data <- as.matrix(data)
  if (is.null(colnames(data)))
    colnames(data) <- paste0("y", seq_len(ncol(data)))

  # Input validation, friendly messages
  if (anyNA(data)) {
    keep <- stats::complete.cases(data)
    if (verbose)
      message(sprintf("Removed %d incomplete row(s); %d retained.",
                      sum(!keep), sum(keep)))
    data <- data[keep, , drop = FALSE]
  }
  if (ncol(data) < 3)
    stop("FNMM requires at least 3 indicators (J >= 3).")
  if (nrow(data) < 5 * ncol(data))
    warning("Sample size is small relative to the number of indicators; ",
            "estimates may be unstable. Consider N >= 5 * J.")

  rho_table <- NULL
  if (identical(rho, "auto")) {
    if (verbose) cat("Step 1/3  Selecting regularization (rho) by BIC ...\n")
    rsel      <- fnmm_rho_select(data, rho_grid = rho_grid, n_starts = 3,
                                 seed = seed, verbose = FALSE)
    rho       <- rsel$rho_selected
    rho_table <- rsel$rho_table
    if (verbose) cat(sprintf("          Selected rho = %.3f\n", rho))
  }

  if (verbose) cat(sprintf("Step 2/3  Fitting FNMM (n_starts = %d) ...\n",
                           n_starts))
  fit <- fnmm_fit(data, rho = rho, n_starts = n_starts,
                  verbose = FALSE, seed = seed)

  boot <- NULL
  if (bootstrap) {
    if (verbose) cat(sprintf("Step 3/3  Bootstrap SEs (B = %d) ...\n", B))
    boot <- fnmm_boot_se(fit, data, B = B, seed = seed, verbose = verbose)
  } else if (verbose) {
    cat("Step 3/3  (bootstrap skipped; set bootstrap = TRUE for SEs)\n")
  }

  fit$rho_table <- rho_table
  fit$boot      <- boot
  rep_obj       <- fnmm_report(fit, boot_res = boot)
  fit$interpretation <- rep_obj

  if (report) print(rep_obj)
  invisible(fit)
}
