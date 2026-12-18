# ============================================================
# File:   fnmm_select.R
# Author: H.-T. Yu
# Desc:   Regularization parameter selection (penalty path with warm
#         starts) and model comparison. v1.1.0.
# ============================================================

#' Fit the FNMM Along a Penalty Path and Select the Penalty by BIC
#'
#' Fits the two-component FNMM at every value of a penalty grid, traversing
#' the grid from the largest (sparsest) to the smallest value. At the first
#' value `n_starts_first` random starts are used; at every subsequent value
#' the solution at the preceding value is used as a warm start together with
#' `n_fresh` fresh random starts, and the start with the largest penalized
#' objective is retained. The penalty is selected by minimizing the BIC of
#' the complete mixture (uniform parameter-counting convention), which is
#' the rule prescribed in the manuscript's workflow. The full profile
#' (mixing proportion, edge count, information criteria, partition
#' agreement between adjacent penalties) is returned for mandatory
#' reporting.
#'
#' @param data A numeric matrix or data frame (N x J).
#' @param rho_grid Numeric vector of candidate penalties (any order; sorted
#'   internally, decreasing). May include 0 (unpenalized network component).
#' @param n_starts_first Integer. Random starts at the first (largest) grid
#'   value. Default `3`.
#' @param n_fresh Integer. Fresh random starts added at each subsequent grid
#'   value in addition to the warm start. Default `1`.
#' @param criterion `"BIC"` (default), `"AIC"`, or `"ICL_BIC"`.
#' @param seed Optional integer seed.
#' @param verbose Logical. Default `FALSE`.
#' @param ... Further arguments passed to [fnmm_fit()] (e.g., `max_iter`,
#'   `tol`, `mean`, `lv_method`).
#'
#' @return An object of class `"fnmm_path"`: a list with `rho_selected`,
#'   `fit_selected`, `rho_table` (one row
#'   per grid value: `rho`, `pi_L`, `n_edges`, `loglik`, `pen_obj`, `AIC`,
#'   `BIC`, `ICL_BIC`, `EN`, `converged`, `n_iter`, `min_delta_obj`,
#'   `start_type` of the retained start, `ARI_next` = adjusted Rand index
#'   between the hard partitions at this and the next smaller penalty),
#'   `at_boundary` (logical: selected value is the smallest or largest grid
#'   value), `criterion`, and `fits` (list of all fits, named by `rho`).
#'
#' @seealso [fnmm_fit()], [fnmm_rho_select()], [fnmm_ebic()],
#'   [plot_fnmm_rho_sensitivity()]
#'
#' @examples
#' data(fnmm_sim)
#' path <- fnmm_rho_path(fnmm_sim, rho_grid = c(0.20, 0.10, 0.05, 0.02),
#'                       n_starts_first = 2, n_fresh = 1, seed = 1)
#' path
#' path$rho_selected
#' summary(path$fit_selected)
#' @export
fnmm_rho_path <- function(data, rho_grid = c(0.30, 0.20, 0.15, 0.10, 0.05, 0.02, 0.01),
                          n_starts_first = 3, n_fresh = 1,
                          criterion = c("BIC", "AIC", "ICL_BIC"),
                          seed = NULL, verbose = FALSE, ...) {
  criterion <- match.arg(criterion)
  data <- as.matrix(data)
  grid <- sort(unique(rho_grid), decreasing = TRUE)
  if (!is.null(seed)) set.seed(seed)
  fits <- vector("list", length(grid)); names(fits) <- as.character(grid)
  prev <- NULL
  for (i in seq_along(grid)) {
    r <- grid[i]
    if (verbose) cat(sprintf("  rho = %.4f ...\n", r))
    fit_r <- tryCatch(
      if (is.null(prev)) {
        fnmm_fit(data, rho = r, n_starts = n_starts_first, verbose = FALSE, ...)
      } else {
        fnmm_fit(data, rho = r, n_starts = n_fresh, verbose = FALSE,
                 warm_start = list(pi_L = prev$pi_L, lambda = prev$lambda,
                                   psi = prev$psi, Omega = prev$Omega, mu = prev$mu),
                 ...)
      },
      error = function(e) NULL)
    fits[[i]] <- fit_r
    if (!is.null(fit_r)) prev <- fit_r
  }
  hard <- lapply(fits, function(f) if (is.null(f)) NULL else as.integer(f$gamma$gamma_L >= 0.5))
  ari_next <- rep(NA_real_, length(grid))
  for (i in seq_len(length(grid) - 1)) {
    if (!is.null(hard[[i]]) && !is.null(hard[[i + 1]]) && requireNamespace("mclust", quietly = TRUE))
      ari_next[i] <- mclust::adjustedRandIndex(hard[[i]], hard[[i + 1]])
  }
  tab <- do.call(rbind, lapply(seq_along(grid), function(i) {
    f <- fits[[i]]
    if (is.null(f)) return(data.frame(
      rho = grid[i], pi_L = NA_real_, n_edges = NA_integer_, loglik = NA_real_,
      pen_obj = NA_real_, AIC = NA_real_, BIC = NA_real_, ICL_BIC = NA_real_,
      EN = NA_real_, converged = NA, degenerate = NA, min_var_ratio = NA_real_,
      n_iter = NA_integer_, min_delta_obj = NA_real_,
      start_type = NA_character_, ARI_next = ari_next[i]))
    data.frame(rho = grid[i], pi_L = f$pi_L, n_edges = f$n_edges, loglik = f$loglik,
               pen_obj = f$pen_obj, AIC = f$AIC, BIC = f$BIC, ICL_BIC = f$ICL_BIC,
               EN = f$EN, converged = f$converged, degenerate = f$degenerate,
               min_var_ratio = f$min_var_ratio, n_iter = f$n_iter,
               min_delta_obj = f$min_delta_obj, start_type = f$start_type,
               ARI_next = ari_next[i])
  }))
  rownames(tab) <- NULL
  crit <- tab[[criterion]]
  # degenerate (spurious) solutions are excluded from the selection
  crit[is.na(tab$degenerate) | tab$degenerate] <- NA
  if (all(is.na(crit))) crit <- tab[[criterion]]
  if (all(is.na(crit))) stop("All penalty-path fits failed.")
  best <- which.min(crit)
  structure(list(rho_selected = grid[best],
                 fit_selected = fits[[best]],
                 rho_table    = tab,
                 at_boundary  = best %in% c(1L, length(grid)),
                 criterion    = criterion,
                 fits         = fits),
            class = "fnmm_path")
}


#' Select the Graphical Lasso Penalty for the FNMM
#'
#' Convenience wrapper around [fnmm_rho_path()] returning the
#' BIC-minimizing penalty and the profile table.
#'
#' @inheritParams fnmm_rho_path
#' @param n_starts Integer. Random starts at the first grid value (passed to
#'   `n_starts_first`). Default `3`.
#' @return A list with `rho_selected`, `rho_table`, `at_boundary`, and
#'   `fit_selected`.
#' @seealso [fnmm_rho_path()], [fnmm_fit()], [fnmm_select()]
#'
#' @examples
#' data(fnmm_sim)
#' rs <- fnmm_rho_select(fnmm_sim, rho_grid = c(0.20, 0.10, 0.05),
#'                       n_starts = 1, seed = 1, verbose = FALSE)
#' rs$rho_selected
#' rs$rho_table[, c("rho", "pi_L", "n_edges", "BIC")]
#' @export
fnmm_rho_select <- function(data,
                            rho_grid = c(0.30, 0.20, 0.15, 0.10, 0.05, 0.02, 0.01),
                            n_starts = 3,
                            seed     = NULL,
                            verbose  = TRUE, ...) {
  p <- fnmm_rho_path(data, rho_grid = rho_grid, n_starts_first = n_starts,
                     seed = seed, verbose = verbose, ...)
  if (verbose) {
    cat("\nPenalty profile:\n")
    print(p$rho_table[, c("rho", "pi_L", "n_edges", "loglik", "BIC", "ICL_BIC", "ARI_next")],
          row.names = FALSE, digits = 5)
    cat(sprintf("\nBIC-selected rho: %.4f%s\n", p$rho_selected,
                if (p$at_boundary) "  (at a grid boundary: extend the grid)" else ""))
  }
  list(rho_selected = p$rho_selected, rho_table = p$rho_table,
       at_boundary = p$at_boundary, fit_selected = p$fit_selected)
}


#' Compare Candidate Models for a FNMM Analysis
#'
#' Fits the K = 1 one-factor CFA, the K = 1 GGM (penalty selected by its own
#' BIC over `rho_grid`), the K = 2 FNMM (penalty selected by its own BIC over
#' the same grid), and optionally unrestricted Gaussian mixtures with
#' component-specific means (\pkg{mclust}, model "VVV"). Every penalized
#' model is tuned separately by the same criterion on the same grid, and all
#' criteria use the uniform parameter-counting convention (means counted for
#' every model: J for common-mean models, K J for unrestricted mixtures).
#'
#' @param data A numeric matrix or data frame (N x J).
#' @param rho_grid Numeric vector of candidate penalties for the GGM and the
#'   FNMM. Default `c(0.30, 0.20, 0.15, 0.10, 0.05, 0.02, 0.01)`.
#' @param K_max Integer. Maximum number of components for the unrestricted
#'   mixtures. Default `3`.
#' @param criteria Character. Sorting criterion: `"BIC"`, `"AIC"`, or
#'   `"ICL_BIC"`. Default `"BIC"`.
#' @param n_starts Integer. Random starts at the first grid value of the
#'   FNMM path. Default `5`.
#' @param seed Optional integer seed.
#' @param ... Further arguments passed to [fnmm_fit()].
#'
#' @return A data frame with one row per candidate model and columns
#'   `model`, `K`, `rho`, `loglik`, `n_params`, `AIC`, `BIC`, `ICL_BIC`, and
#'   `delta_<criteria>`.
#' @seealso [fnmm_compare()] (the full comparison of the article, including
#'   factor and network mixtures), [fnmm_fit()], [fnmm_rho_path()],
#'   [fnmm_table_model()], [plot_fnmm_model_comparison()]
#'
#' @examples
#' data(fnmm_sim)
#' sel <- fnmm_select(fnmm_sim, rho_grid = c(0.20, 0.10, 0.05), K_max = 2,
#'                    n_starts = 1, seed = 1)
#' sel
#' @export
fnmm_select <- function(data, rho_grid = c(0.30, 0.20, 0.15, 0.10, 0.05, 0.02, 0.01),
                        K_max = 3, criteria = "BIC", n_starts = 5, seed = NULL, ...) {
  data <- as.matrix(data)
  N    <- nrow(data)
  J    <- ncol(data)
  if (is.null(colnames(data))) colnames(data) <- paste0("y", seq_len(J))
  results <- list()

  cfa_fit <- tryCatch(fit_cfa(data, estimator = "ML"), error = function(e) NULL)
  if (!is.null(cfa_fit) && isTRUE(cfa_fit$converged)) {
    results[["K1_CFA"]] <- data.frame(
      model = "K=1 CFA", K = 1L, rho = NA_real_, loglik = cfa_fit$loglik,
      n_params = cfa_fit$n_params, AIC = cfa_fit$AIC, BIC = cfa_fit$BIC,
      ICL_BIC = cfa_fit$BIC)
  }

  ggm_fit <- tryCatch(fit_ggm(data, rho = NULL, rho_grid = rho_grid), error = function(e) NULL)
  if (!is.null(ggm_fit)) {
    results[["K1_GGM"]] <- data.frame(
      model = "K=1 GGM", K = 1L, rho = ggm_fit$rho, loglik = ggm_fit$loglik,
      n_params = ggm_fit$n_params, AIC = ggm_fit$AIC, BIC = ggm_fit$BIC,
      ICL_BIC = ggm_fit$BIC)
  }

  path <- fnmm_rho_path(data, rho_grid = rho_grid, n_starts_first = n_starts,
                        seed = seed, ...)
  f2 <- path$fit_selected
  results[["K2_FNMM"]] <- data.frame(
    model = "K=2 FNMM", K = 2L, rho = path$rho_selected, loglik = f2$loglik,
    n_params = f2$n_params, AIC = f2$AIC, BIC = f2$BIC, ICL_BIC = f2$ICL_BIC)

  if (K_max >= 2 && requireNamespace("mclust", quietly = TRUE)) {
    for (K in 2:K_max) {
      mc_fit <- .mclust_vvv(scale(data, center = TRUE, scale = FALSE), K)
      if (!is.null(mc_fit)) {
        z  <- pmin(pmax(mc_fit$z, 1e-12), 1 - 1e-12)
        EN <- -sum(z * log(z))
        bic <- -2 * mc_fit$loglik + log(N) * mc_fit$df
        results[[paste0("K", K, "_unrestricted")]] <- data.frame(
          model = paste0("K=", K, " unrestricted Gaussian mixture"), K = K,
          rho = NA_real_, loglik = mc_fit$loglik, n_params = mc_fit$df,
          AIC = -2 * mc_fit$loglik + 2 * mc_fit$df, BIC = bic, ICL_BIC = bic + 2 * EN)
      }
    }
  }

  out <- do.call(rbind, results)
  rownames(out) <- NULL
  if (criteria %in% names(out)) {
    out[[paste0("delta_", criteria)]] <- out[[criteria]] - min(out[[criteria]], na.rm = TRUE)
    out <- out[order(out[[criteria]], na.last = TRUE), ]
  }
  out
}
