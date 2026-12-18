# ============================================================
# File:   fnmm_typed.R
# Author: H.-T. Yu
# Desc:   K-component typed structure mixtures (factor-type and
#         network-type components in any composition) estimated by
#         the same penalized ECM algorithm as fnmm_fit(), with the
#         K-component common-mean CM-step. v1.1.0 (promoted from the
#         R1 analysis script fnmm_flex()).
# ============================================================

#' Fit a K-Component Typed Structure Mixture
#'
#' Estimates a finite mixture whose components are either factor-type
#' (one-factor covariance) or network-type (penalized precision matrix),
#' in any composition, under a common mean vector (assumption A5). The
#' objective is \eqn{\ell(\theta) - N \rho \sum_{k \in Net} \sum_{j<l}
#' |\omega_{k,jl}|}. The algorithm is the ECM algorithm of [fnmm_fit()]
#' with K posterior columns: E-step; mixing weights; common mean
#' \eqn{\hat\mu = [\sum_k N_k \Sigma_k^{-1}]^{-1} \sum_k \Sigma_k^{-1}
#' \sum_i \gamma_{ik} y_i}; each factor-type component by exact weighted
#' one-factor maximum likelihood; each network-type component by the
#' graphical lasso with penalty \code{rho * N / N_k}.
#'
#' @param data A numeric matrix or data frame (N x J).
#' @param types Character vector of length K with entries `"LV"` or `"NET"`.
#' @param rho Numeric scalar penalty (same scale as in [fnmm_fit()]).
#' @param max_iter,tol Convergence settings on the penalized objective.
#' @param n_starts Integer. Random starts (start 1 is k-means based).
#' @param seed Optional integer seed.
#' @param mean `"estimate"` (default) or `"fixed"` (zero after centering).
#' @param warm_start Optional list with `pi`, `pars`, `mu` from a previous fit.
#' @param verbose Logical.
#' @param var_floor Numeric. Degeneracy threshold on the ratio of a component's
#'   implied item variance to the pooled item variance. Default `1e-3`.
#'
#' @return A list of class `"fnmm_typed"` with `pi`, `mu`, `pars` (per
#'   component: `lambda`, `psi` or `Omega`), `types`, `gamma` (N x K),
#'   `loglik`, `pen_obj`, `min_delta_obj`, `converged`, `n_iter`, `edges`
#'   (per component; NA for factor-type), `n_params` (uniform convention),
#'   `EN`, `AIC`, `BIC`, `ICL_BIC`, `hard` (max-posterior assignment),
#'   `ll_range` (range of the penalized objective across starts), `N`, `J`,
#'   `rho`.
#' @seealso [fnmm_fit()], [fnmm_typed_path()], [fnmm_compare()]
#'
#' @examples
#' data(fnmm_sim)
#' # The two-component FNMM written as a typed mixture (factor + network)
#' tf <- fnmm_fit_typed(fnmm_sim, types = c("LV", "NET"), rho = 0.10,
#'                      n_starts = 2, seed = 1)
#' tf
#' # A factor mixture (two one-factor components)
#' fm <- fnmm_fit_typed(fnmm_sim, types = c("LV", "LV"), n_starts = 2, seed = 1)
#' c(FNMM = tf$BIC, factor_mixture = fm$BIC)
#' @export
fnmm_fit_typed <- function(data, types, rho = 0.10, max_iter = 300, tol = 1e-5,
                           n_starts = 10, seed = NULL, mean = c("estimate", "fixed"),
                           warm_start = NULL, verbose = FALSE, var_floor = 1e-3) {
  mean <- match.arg(mean)
  if (!is.null(seed)) set.seed(seed)
  data <- as.matrix(data)
  if (is.null(colnames(data))) colnames(data) <- paste0("y", seq_len(ncol(data)))
  data <- scale(data, center = TRUE, scale = FALSE); attr(data, "scaled:center") <- NULL
  N <- nrow(data); J <- ncol(data); K <- length(types)
  types <- match.arg(types, c("LV", "NET"), several.ok = TRUE)
  comp_sigma <- function(par, type) {
    if (type == "LV") .make_pd(.cfa_sigma(par$lambda, par$psi))
    else .make_pd(tryCatch(solve(par$Omega), error = function(e) MASS::ginv(par$Omega)))
  }
  penalty_of <- function(pars) {
    N * rho * sum(vapply(seq_len(K), function(k)
      if (types[k] == "NET") sum(abs(pars[[k]]$Omega[upper.tri(pars[[k]]$Omega)])) else 0,
      numeric(1)))
  }
  best <- NULL; best_obj <- -Inf; obj_ends <- numeric(0)
  pooled_var <- apply(data, 2, stats::var)
  starts <- seq_len(n_starts + !is.null(warm_start))
  for (s in starts) {
    use_warm <- !is.null(warm_start) && s == 1
    if (use_warm) {
      pars <- warm_start$pars; pi_k <- warm_start$pi
      mu <- if (!is.null(warm_start$mu)) warm_start$mu else rep(0, J)
      G <- NULL
    } else {
      if (s == 1 + !is.null(warm_start)) {
        km <- tryCatch(stats::kmeans(data, centers = K, nstart = 5), error = function(e) NULL)
        G <- matrix(0.1 / (K - 1), N, K)
        if (!is.null(km)) for (k in seq_len(K)) G[km$cluster == k, k] <- 0.9
        else G <- matrix(stats::rgamma(N * K, 1), N, K)
      } else G <- matrix(stats::rgamma(N * K, 1), N, K)
      G <- G / rowSums(G)
      pars <- vector("list", K); pi_k <- rep(1 / K, K); mu <- rep(0, J)
    }
    obj_prev <- -Inf; converged <- FALSE; degenerate <- FALSE; n_iter <- 0; obj_trace <- numeric(max_iter)
    for (iter in seq_len(max_iter)) {
      n_iter <- iter
      if (!is.null(G)) {
        # ---- CM-steps given the current posteriors ----
        pi_k <- pmax(colMeans(G), 1e-8); pi_k <- pi_k / sum(pi_k)
        if (mean == "estimate" && !any(vapply(pars, is.null, logical(1)))) {
          A <- matrix(0, J, J); b <- rep(0, J)
          for (k in seq_len(K)) {
            Sk <- comp_sigma(pars[[k]], types[k])
            Ski <- tryCatch(solve(Sk), error = function(e) MASS::ginv(Sk))
            A <- A + sum(G[, k]) * Ski
            b <- b + as.numeric(Ski %*% colSums(data * G[, k]))
          }
          mu_new <- tryCatch(as.numeric(solve(A, b)), error = function(e) NULL)
          if (!is.null(mu_new) && !anyNA(mu_new)) mu <- mu_new
        }
        for (k in seq_len(K)) {
          wk <- sum(G[, k])
          if (wk > J + 2) {
            if (types[k] == "LV") {
              lv <- .fnmm_mstep_lv(data, G[, k], mu, J, start = pars[[k]])
              if (isTRUE(lv$degenerate)) degenerate <- TRUE
              pars[[k]] <- list(lambda = lv$lambda, psi = lv$psi)
            } else {
              Om <- .fnmm_mstep_net(data, G[, k], mu, rho = rho, N = N,
                                    Omega_prev = pars[[k]]$Omega)
              if (isTRUE(attr(Om, "degenerate"))) degenerate <- TRUE
              attr(Om, "degenerate") <- NULL
              pars[[k]] <- list(Omega = Om)
            }
          } else if (is.null(pars[[k]])) {
            pars[[k]] <- if (types[k] == "LV")
              list(lambda = rep(0.3, J), psi = rep(0.7, J)) else list(Omega = diag(J))
          }
        }
      }
      # ---- E-step ----
      LD <- sapply(seq_len(K), function(k)
        log(pi_k[k]) + mvtnorm::dmvnorm(data, mean = mu,
                                        sigma = comp_sigma(pars[[k]], types[k]), log = TRUE))
      m  <- apply(LD, 1, max); lse <- m + log(rowSums(exp(LD - m)))
      G  <- exp(LD - lse); G <- pmin(pmax(G, 1e-12), 1 - 1e-12); G <- G / rowSums(G)
      ll <- sum(lse)
      obj <- ll - penalty_of(pars)
      obj_trace[iter] <- obj
      if (is.finite(obj) && is.finite(obj_prev) && abs(obj - obj_prev) < tol) { converged <- TRUE; break }
      obj_prev <- obj
    }
    obj_trace <- obj_trace[seq_len(n_iter)]
    obj_ends <- c(obj_ends, obj)
    mvr <- .min_var_ratio(lapply(seq_len(K), function(k) comp_sigma(pars[[k]], types[k])), pooled_var)
    degenerate <- degenerate || any(colSums(G) <= J + 2) || !is.finite(mvr) || mvr < var_floor
    take <- is.finite(obj) && (is.null(best) || (!degenerate && best$degenerate) ||
                               (degenerate == best$degenerate && obj > best_obj))
    if (take) {
      best_obj <- obj
      best <- list(pi = pi_k, mu = stats::setNames(mu, colnames(data)), pars = pars,
                   gamma = G, loglik = ll, pen_obj = obj, types = types,
                   obj_trace = obj_trace,
                   min_delta_obj = if (n_iter > 1) min(diff(obj_trace)) else NA_real_,
                   converged = converged, degenerate = degenerate, min_var_ratio = mvr,
                   n_iter = n_iter, start = s,
                   start_type = if (use_warm) "warm" else "random")
    }
  }
  if (is.null(best)) stop("all starts failed")
  edges <- vapply(seq_along(types), function(k)
    if (types[k] == "NET") .count_edges(best$pars[[k]]$Omega) else NA_integer_, integer(1))
  p_eff <- (K - 1) + (if (mean == "estimate") J else 0) +
    sum(ifelse(types == "LV", 2 * J, J + ifelse(is.na(edges), 0, edges)))
  Gc <- pmin(pmax(best$gamma, 1e-12), 1 - 1e-12)
  EN <- -sum(Gc * log(Gc))
  best$edges <- edges; best$n_params <- p_eff; best$EN <- EN
  best$ll_range <- diff(range(obj_ends[is.finite(obj_ends)]))
  best$AIC <- -2 * best$loglik + 2 * p_eff
  best$BIC <- -2 * best$loglik + log(N) * p_eff
  best$ICL_BIC <- best$BIC + 2 * EN
  best$hard <- max.col(best$gamma)
  best$N <- N; best$J <- J; best$rho <- rho; best$mean <- mean
  class(best) <- "fnmm_typed"
  best
}


#' Fit a Typed Structure Mixture Along a Penalty Path
#'
#' Applies [fnmm_fit_typed()] over a penalty grid (largest to smallest,
#' warm starts plus `n_fresh` fresh starts at each subsequent value) and
#' selects the penalty by the model's own BIC. Compositions without a
#' network-type component are fitted once (no penalty).
#'
#' @inheritParams fnmm_fit_typed
#' @param rho_grid Numeric vector of candidate penalties.
#' @param n_starts_first,n_fresh Starts at the first grid value and fresh
#'   starts at subsequent values.
#' @param ... Further arguments passed to [fnmm_fit_typed()].
#' @return An object of class `"fnmm_typed_path"`: a list with
#'   `rho_selected`, `fit_selected`, `rho_table`, `at_boundary`, and `fits`.
#' @seealso [fnmm_fit_typed()], [fnmm_compare()], [fnmm_ebic()]
#'
#' @examples
#' data(fnmm_sim)
#' # Network mixture (two network-type components) over a short grid
#' np <- fnmm_typed_path(fnmm_sim[, 1:6], c("NET", "NET"),
#'                       rho_grid = c(0.20, 0.10), n_starts_first = 1,
#'                       n_fresh = 0, seed = 1)
#' np
#' @export
fnmm_typed_path <- function(data, types, rho_grid = c(0.30, 0.20, 0.15, 0.10, 0.05, 0.02, 0.01),
                            n_starts_first = 10, n_fresh = 2, seed = NULL, ...) {
  if (!any(types == "NET")) {
    f <- fnmm_fit_typed(data, types, rho = 0, n_starts = n_starts_first, seed = seed, ...)
    tab <- data.frame(rho = NA_real_, loglik = f$loglik, BIC = f$BIC, ICL_BIC = f$ICL_BIC,
                      pi = paste(sprintf("%.3f", f$pi), collapse = "/"), converged = f$converged,
                      degenerate = f$degenerate, min_var_ratio = f$min_var_ratio)
    return(structure(list(rho_selected = NA_real_, fit_selected = f, rho_table = tab,
                          at_boundary = FALSE, fits = list(f)),
                     class = "fnmm_typed_path"))
  }
  grid <- sort(unique(rho_grid), decreasing = TRUE)
  if (!is.null(seed)) set.seed(seed)
  fits <- vector("list", length(grid)); names(fits) <- as.character(grid); prev <- NULL
  for (i in seq_along(grid)) {
    fits[[i]] <- tryCatch(
      if (is.null(prev)) fnmm_fit_typed(data, types, rho = grid[i], n_starts = n_starts_first, ...)
      else fnmm_fit_typed(data, types, rho = grid[i], n_starts = n_fresh,
                          warm_start = list(pi = prev$pi, pars = prev$pars, mu = prev$mu), ...),
      error = function(e) NULL)
    if (!is.null(fits[[i]])) prev <- fits[[i]]
  }
  tab <- do.call(rbind, lapply(seq_along(grid), function(i) {
    f <- fits[[i]]
    if (is.null(f)) return(data.frame(rho = grid[i], loglik = NA, BIC = NA, ICL_BIC = NA,
                                      pi = NA, edges = NA, converged = NA))
    data.frame(rho = grid[i], loglik = f$loglik, BIC = f$BIC, ICL_BIC = f$ICL_BIC,
               pi = paste(sprintf("%.3f", f$pi), collapse = "/"),
               edges = paste(f$edges, collapse = "/"), converged = f$converged,
               degenerate = f$degenerate, min_var_ratio = f$min_var_ratio,
               min_delta_obj = f$min_delta_obj, start_type = f$start_type)
  }))
  rownames(tab) <- NULL
  crit <- tab$BIC; crit[is.na(tab$degenerate) | tab$degenerate] <- NA
  if (all(is.na(crit))) crit <- tab$BIC
  best <- which.min(crit)
  structure(list(rho_selected = grid[best], fit_selected = fits[[best]], rho_table = tab,
                 at_boundary = best %in% c(1L, length(grid)), fits = fits),
            class = "fnmm_typed_path")
}
