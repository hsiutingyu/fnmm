# ============================================================
# File:   fnmm_methods.R
# Author: H.-T. Yu
# Desc:   S3 methods for objects of class "fnmm".
# ============================================================

#' Print Method for FNMM Fits
#'
#' Concise display of parameter estimates and information criteria for an
#' object of class `"fnmm"`.
#'
#' @param x An object of class `"fnmm"` returned by [fnmm_fit()].
#' @param ... Ignored.
#'
#' @return `x`, invisibly.
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' print(fit)
#' @export
print.fnmm <- function(x, ...) {
  cat("====================================================\n")
  cat("Factor-Network Mixture Model (FNMM)\n")
  cat("====================================================\n")
  cat(sprintf("  Observations:       %d\n",   x$N))
  cat(sprintf("  Indicators:         %d\n",   x$J))
  cat(sprintf("  Regularization rho: %.3f\n", x$rho))
  cat(sprintf("  Convergence:        %s (iter = %d)\n",
              ifelse(x$converged, "YES", "NO"), x$n_iter))
  cat(sprintf("  Log-likelihood:     %.4f\n", x$loglik))
  cat(sprintf("  AIC:                %.2f\n", x$AIC))
  cat(sprintf("  BIC:                %.2f\n", x$BIC))
  cat(sprintf("  ICL-BIC:            %.2f\n", x$ICL_BIC))
  cat(sprintf("  Free parameters:    %d\n",   x$n_params))
  cat("----------------------------------------------------\n")
  cat(sprintf("  pi_L (LV proportion):      %.4f\n", x$pi_L))
  cat(sprintf("  pi_N (Network proportion): %.4f\n", 1 - x$pi_L))
  cat("  CFA loadings (lambda) and residual variances (psi):\n")
  df <- data.frame(
    Item   = x$colnames,
    Lambda = round(x$lambda, 4),
    Psi    = round(x$psi,    4)
  )
  print(df, row.names = FALSE)
  cat("----------------------------------------------------\n")
  n_edges <- if (!is.null(x$n_edges)) x$n_edges else .count_edges(x$Omega)
  cat(sprintf("  Network edges (non-zero): %d\n", as.integer(n_edges)))
  invisible(x)
}

#' Summary Method for FNMM Fits
#'
#' Extended display including component classification, posterior entropy
#' diagnostics, and the partial correlation edge list.
#'
#' @param object An object of class `"fnmm"` returned by [fnmm_fit()].
#' @param ... Ignored.
#'
#' @return `object`, invisibly.
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' summary(fit)
#' coef(fit)$pi_L
#' logLik(fit)
#' @export
summary.fnmm <- function(object, ...) {
  print.fnmm(object)

  cat("\n--- Classification Summary ---\n")
  cls <- fnmm_classify(object)
  tab <- table(cls$class)
  cat(sprintf("  LV class:      n = %d (%.1f%%)\n",
              tab["LV"],      100 * tab["LV"] / object$N))
  cat(sprintf("  Network class: n = %d (%.1f%%)\n",
              tab["Network"], 100 * tab["Network"] / object$N))

  ent <- fnmm_entropy(object)
  cat("\n--- Posterior Entropy ---\n")
  cat(sprintf("  Mean H: %.4f (H_max = %.4f, relative = %.3f)\n",
              ent$H_bar, ent$H_max, ent$relative_H))
  cat(sprintf("  Confident LV  (gamma > 0.85): %d (%.1f%%)\n",
              ent$n_confident_LV,  100 * ent$n_confident_LV  / object$N))
  cat(sprintf("  Confident Net (gamma < 0.15): %d (%.1f%%)\n",
              ent$n_confident_Net, 100 * ent$n_confident_Net / object$N))
  cat(sprintf("  Ambiguous     (0.15-0.85):    %d (%.1f%%)\n",
              ent$n_ambiguous,     100 * ent$n_ambiguous     / object$N))

  cat("\n--- Network Edges (non-zero partial correlations) ---\n")
  pcor <- object$pcor
  ut   <- which(upper.tri(pcor) & pcor != 0, arr.ind = TRUE)
  if (nrow(ut) > 0) {
    edge_df <- data.frame(
      Item_i = object$colnames[ut[, 1]],
      Item_j = object$colnames[ut[, 2]],
      Pcor   = round(pcor[ut], 4)
    )
    edge_df <- edge_df[order(abs(edge_df$Pcor), decreasing = TRUE), ]
    print(edge_df, row.names = FALSE)
  } else {
    cat("  No edges selected.\n")
  }
  invisible(object)
}

#' @export
coef.fnmm <- function(object, ...) {
  list(pi_L   = object$pi_L,
       lambda = object$lambda,
       psi    = object$psi,
       Omega  = object$Omega)
}

#' @export
logLik.fnmm <- function(object, ...) {
  structure(object$loglik, df = object$n_params, nobs = object$N, class = "logLik")
}

#' @export
AIC.fnmm <- function(object, ...) object$AIC

#' @export
BIC.fnmm <- function(object, ...) object$BIC

#' Plot Method for FNMM Fits
#'
#' Draws the four-panel diagnostic summary of [plot_fnmm_summary()].
#'
#' @param x An object of class `"fnmm"`.
#' @param boot_res Optional output of [fnmm_boot_se()].
#' @param labels Optional named character vector of item labels.
#' @param ... Ignored.
#'
#' @return A `patchwork` object, invisibly.
#' @seealso [plot_fnmm_summary()], [plot_fnmm_dashboard()],
#'   [plot_fnmm_structure()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' plot(fit)
#' @export
plot.fnmm <- function(x, boot_res = NULL, labels = NULL, ...) {
  plot_fnmm_summary(x, boot_res = boot_res, labels = labels)
}
