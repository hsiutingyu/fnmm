# ============================================================
# File:   fit_ggm.R
# Author: H.-T. Yu
# Desc:   Pure GGM via graphical lasso. Exported.
# ============================================================

#' Fit a Gaussian Graphical Model via Graphical Lasso
#'
#' Estimates a Gaussian Graphical Model (GGM) precision matrix using the
#' graphical lasso algorithm (Friedman, Hastie, & Tibshirani, 2008) as
#' implemented in \pkg{glasso}. Returns an object of class `"fnmm_ggm"`
#' with the precision matrix, partial correlations, edge list, and
#' information criteria. Intended as a baseline comparator for
#' [fnmm_fit()] and [fnmm_select()].
#'
#' @param data A numeric matrix or data frame (N x J).
#' @param rho Numeric scalar. Graphical lasso regularization parameter
#'   (penalty on off-diagonal precision elements). Larger values yield
#'   sparser networks. Default `0.1`. `NULL` selects the penalty by the
#'   model's own BIC over `rho_grid` (uniform parameter counting).
#' @param penalize.diag Logical. Whether to penalize the diagonal elements
#'   of the precision matrix. Default `FALSE`.
#' @param item_labels Optional named character vector of human-readable
#'   node labels for printing and plotting.
#' @param center Logical. Mean-center columns before fitting. Default `TRUE`.
#' @param rho_grid Numeric vector of candidate penalties used when `rho = NULL`.
#' @param count_mean Logical. Count the J mean parameters in `n_params`
#'   (uniform convention of the manuscript). Default `TRUE`.
#'
#' @return An object of class `"fnmm_ggm"`, a named list containing:
#'   \describe{
#'     \item{`Omega`}{J x J precision matrix.}
#'     \item{`Sigma`}{J x J covariance matrix (`solve(Omega)`).}
#'     \item{`pcor`}{J x J partial correlation matrix.}
#'     \item{`rho`}{Regularization parameter used.}
#'     \item{`n_edges`}{Number of non-zero off-diagonal edges.}
#'     \item{`edges_df`}{Data frame of selected edges with partial
#'       correlations, sorted by `|Pcor|` descending.}
#'     \item{`loglik`}{Gaussian log-likelihood.}
#'     \item{`AIC`, `BIC`}{Information criteria.}
#'     \item{`n_params`}{Number of free parameters (edges + diagonal + J means
#'       when `count_mean = TRUE`).}
#'     \item{`rho_table`}{Selection table over `rho_grid` (when `rho = NULL`).}
#'     \item{`item_names`}{Character vector of indicator names.}
#'     \item{`N`, `J`}{Sample size and number of indicators.}
#'   }
#'
#' @seealso [fit_cfa()], [fnmm_fit()], [fnmm_rho_select()]
#'
#' @references
#' Friedman, J., Hastie, T., & Tibshirani, R. (2008). Sparse inverse
#' covariance estimation with the graphical lasso.
#' *Biostatistics*, *9*(3), 432--441. \doi{10.1093/biostatistics/kxm045}
#'
#' @examples
#' data(fnmm_sim)
#' ggm <- fit_ggm(fnmm_sim, rho = 0.10)
#' ggm
#'
#' # Penalty selected by the GGM's own BIC over a grid
#' ggm_sel <- fit_ggm(fnmm_sim, rho = NULL, rho_grid = c(0.20, 0.10, 0.05, 0.02))
#' ggm_sel$rho_table
#' @export
fit_ggm <- function(data, rho = 0.1, penalize.diag = FALSE,
                    item_labels = NULL, center = TRUE,
                    rho_grid = c(0.30, 0.20, 0.15, 0.10, 0.05, 0.02, 0.01),
                    count_mean = TRUE) {
  data       <- as.matrix(data)
  N          <- nrow(data)
  J          <- ncol(data)
  item_names <- colnames(data)
  if (is.null(item_names)) {
    item_names  <- paste0("y", seq_len(J))
    colnames(data) <- item_names
  }

  if (center) data <- scale(data, center = TRUE, scale = FALSE)
  S <- stats::cov(data) * (N - 1) / N   # ML (divisor N) second-moment matrix

  # Penalty selection by the model's own BIC over the grid (rho = NULL).
  rho_table <- NULL
  if (is.null(rho)) {
    grid <- sort(unique(rho_grid), decreasing = TRUE)
    rows <- lapply(grid, function(r) {
      g <- .glasso_safe(S, rho = r, penalize.diagonal = penalize.diag)
      if (is.null(g)) return(data.frame(rho = r, n_edges = NA, loglik = NA, BIC = NA))
      Om <- .make_pd((g$wi + t(g$wi)) / 2)
      Sg <- .make_pd(tryCatch(solve(Om), error = function(e) MASS::ginv(Om)))
      ll <- sum(mvtnorm::dmvnorm(data, mean = rep(0, J), sigma = Sg, log = TRUE))
      ne <- .count_edges(Om)
      np <- ne + J + (if (count_mean) J else 0)
      data.frame(rho = r, n_edges = ne, loglik = ll, BIC = -2 * ll + log(N) * np)
    })
    rho_table <- do.call(rbind, rows)
    rho <- rho_table$rho[which.min(rho_table$BIC)]
  }

  gl_fit <- .glasso_safe(S, rho = rho, penalize.diagonal = penalize.diag)
  if (is.null(gl_fit)) stop("glasso failed to converge; try a larger rho value.")

  Omega <- gl_fit$wi
  Omega <- .make_pd((Omega + t(Omega)) / 2)
  rownames(Omega) <- colnames(Omega) <- item_names

  Sigma <- tryCatch(
    solve(Omega),
    error = function(e) .make_pd(MASS::ginv(Omega))
  )
  Sigma <- .make_pd((Sigma + t(Sigma)) / 2)
  rownames(Sigma) <- colnames(Sigma) <- item_names

  pcor <- .pcor_from_omega(Omega)
  rownames(pcor) <- colnames(pcor) <- item_names

  ut_idx   <- which(upper.tri(Omega) & abs(Omega) > 1e-8, arr.ind = TRUE)
  edges_df <- if (nrow(ut_idx) > 0) {
    data.frame(
      Item_i = item_names[ut_idx[, 1]],
      Item_j = item_names[ut_idx[, 2]],
      Omega  = round(Omega[ut_idx], 4),
      Pcor   = round(pcor[ut_idx],  4),
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(Item_i = character(0), Item_j = character(0),
               Omega  = numeric(0),   Pcor   = numeric(0))
  }

  n_edges  <- nrow(edges_df)
  n_params <- n_edges + J + (if (count_mean) J else 0)   # uniform convention

  loglik  <- sum(mvtnorm::dmvnorm(data, mean = rep(0, J),
                                   sigma = Sigma, log = TRUE))

  structure(
    list(
      Omega       = Omega,
      Sigma       = Sigma,
      pcor        = pcor,
      rho         = rho,
      n_edges     = n_edges,
      edges_df    = edges_df,
      loglik      = loglik,
      AIC         = -2 * loglik + 2 * n_params,
      BIC         = -2 * loglik + log(N) * n_params,
      n_params    = n_params,
      rho_table   = rho_table,
      S           = S,
      item_names  = item_names,
      item_labels = item_labels,
      N           = N,
      J           = J
    ),
    class = "fnmm_ggm"
  )
}


# ---------- S3 methods for "fnmm_ggm" ----------------------------------------

#' @export
print.fnmm_ggm <- function(x, ...) {
  cat("====================================================\n")
  cat("Pure GGM (Gaussian Graphical Model)\n")
  cat("====================================================\n")
  cat(sprintf("  Observations: %d  |  Indicators: %d\n", x$N, x$J))
  cat(sprintf("  Regularization rho: %.3f\n", x$rho))
  cat(sprintf("  Log-lik: %.4f  |  AIC: %.2f  |  BIC: %.2f\n",
              x$loglik, x$AIC, x$BIC))
  cat(sprintf("  Non-zero edges: %d of %d possible (density = %.3f)\n",
              x$n_edges, choose(x$J, 2),
              x$n_edges / choose(x$J, 2)))
  if (nrow(x$edges_df) > 0) {
    cat("  Selected edges (partial correlations):\n")
    print(x$edges_df[order(abs(x$edges_df$Pcor), decreasing = TRUE), ],
          row.names = FALSE)
  }
  invisible(x)
}

#' @export
summary.fnmm_ggm <- function(object, ...) print.fnmm_ggm(object, ...)

#' @export
coef.fnmm_ggm <- function(object, ...) {
  list(Omega = object$Omega, pcor = object$pcor)
}

#' @export
logLik.fnmm_ggm <- function(object, ...) {
  structure(object$loglik, df = object$n_params, nobs = object$N, class = "logLik")
}

#' @export
AIC.fnmm_ggm <- function(object, ...) object$AIC

#' @export
BIC.fnmm_ggm <- function(object, ...) object$BIC
