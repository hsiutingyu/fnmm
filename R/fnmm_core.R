# ============================================================
# File:   fnmm_core.R
# Author: H.-T. Yu
# Desc:   FNMM warm-start initialization and main ECM fitting.
#         v1.1.0: penalized objective l_rho = l - N rho sum_{j<k}|omega_jk|;
#         ECM with closed-form common-mean step (assumption A5);
#         convergence and start selection on l_rho; monotonicity audit;
#         fixed-scale glasso penalty (rho * N / N_Net); uniform counting.
# ============================================================

#' Generate Warm-Start Initializations for the FNMM ECM Algorithm
#'
#' Produces structured initial parameter vectors for the multi-start ECM
#' algorithm used in [fnmm_fit()]. Start 1 is CFA-anchored (one-factor
#' maximum-likelihood estimates with small random perturbation), Start 2 is
#' GGM-anchored (near-zero loadings with full-sample glasso precision
#' matrix), and subsequent starts use random perturbations for basin
#' coverage.
#'
#' @param data A numeric matrix or data frame (N x J), mean-centered.
#' @param n_starts Integer. Number of initializations to generate.
#'   Default `5`.
#' @param seed Optional integer random seed.
#'
#' @return A list of length `n_starts`. Each element is a named list with
#'   `pi_L`, `lambda`, `psi`, `Omega`, and `mu` (initial common mean, zero
#'   for centered data).
#'
#' @seealso [fnmm_fit()]
#'
#' @examples
#' data(fnmm_sim)
#' inits <- fnmm_init(scale(fnmm_sim, scale = FALSE), n_starts = 3, seed = 1)
#' length(inits)
#' str(inits[[1]])
#' @export
fnmm_init <- function(data, n_starts = 5, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  J          <- ncol(data)
  item_names <- colnames(data)
  if (is.null(item_names)) item_names <- paste0("y", seq_len(J))
  colnames(data) <- item_names
  S <- stats::cov(data)

  cfa_warm <- .ml_onefactor(S)
  gl_warm <- tryCatch({
    gl <- glasso::glasso(.make_pd(S), rho = 0.10, penalize.diagonal = FALSE)
    .make_pd((gl$wi + t(gl$wi)) / 2)
  }, error = function(e) diag(J))

  inits <- vector("list", n_starts)
  for (k in seq_len(n_starts)) {
    if (k == 1 && !is.null(cfa_warm)) {
      pi_L   <- stats::runif(1, 0.50, 0.70)
      lambda <- cfa_warm$lambda * stats::runif(J, 0.85, 1.15)
      psi    <- pmax(cfa_warm$psi  * stats::runif(J, 0.85, 1.15), 0.005)
      Omega  <- diag(J)
    } else if (k == 2) {
      pi_L   <- stats::runif(1, 0.25, 0.45)
      lambda <- sqrt(diag(S)) * stats::runif(J, 0.1, 0.3)
      psi    <- pmax(diag(S) - lambda^2, 0.05)
      Omega  <- gl_warm
    } else {
      pi_L   <- stats::runif(1, 0.25, 0.75)
      lambda <- sqrt(diag(S)) * stats::runif(J, 0.4, 0.8)
      psi    <- pmax(diag(S) - lambda^2, 0.05)
      Omega  <- diag(1 / pmax(diag(S), 0.01), J) +
                matrix(stats::runif(J * J, -0.02, 0.02), J, J)
      Omega  <- .make_pd((Omega + t(Omega)) / 2)
    }
    inits[[k]] <- list(pi_L = pi_L, lambda = lambda, psi = psi, Omega = Omega,
                       mu = rep(0, J))
  }
  inits
}


#' Fit a Factor-Network Mixture Model
#'
#' Estimates the two-component FNMM by penalized maximum likelihood using a
#' multi-start expectation-conditional-maximization (ECM) algorithm. The
#' objective is the penalized observed-data log-likelihood
#' \deqn{\ell_\rho(\theta) = \ell(\theta) - N \rho \sum_{j<k} |\omega_{jk}|,}
#' where \eqn{\ell} is the observed-data log-likelihood of the two-component
#' Gaussian mixture with a common mean vector (assumption A5), a
#' one-factor covariance in the factor component, and a precision matrix in
#' the network component. Each iteration performs an E-step followed by four
#' conditional-maximization steps: the mixing proportion, the common mean
#' (closed form, precision-weighted), the factor parameters (exact weighted
#' one-factor maximum likelihood), and the precision matrix (graphical lasso
#' with penalty \code{rho * N / N_Net}, which keeps the penalty term of the
#' objective fixed across iterations). The penalized objective is
#' non-decreasing along the iterations; its minimum one-step change is
#' returned as a monotonicity audit.
#'
#' @param data A numeric matrix or data frame (N x J) of item responses.
#'   Columns are mean-centered internally; the common mean is then
#'   estimated (default) or fixed at zero.
#' @param rho Numeric scalar. Penalty parameter on the per-observation
#'   scale of the graphical lasso (at \code{pi_L = 0} the objective is the
#'   graphical lasso with penalty \code{rho} on the full sample). Default
#'   `0.1`. Use [fnmm_rho_path()] or [fnmm_rho_select()] for data-adaptive
#'   selection. `rho = 0` gives an unpenalized (saturated) network component.
#' @param max_iter Integer. Maximum ECM iterations per start. Default `300`.
#' @param tol Numeric. Convergence criterion on the absolute change in the
#'   penalized objective. Default `1e-5`.
#' @param n_starts Integer. Number of random initializations. Default `5`.
#' @param verbose Logical. Print iteration progress. Default `TRUE`.
#' @param seed Optional integer random seed for reproducibility.
#' @param mean Character. `"estimate"` (default) updates the common mean by
#'   its closed-form conditional-maximization step; `"fixed"` keeps it at
#'   the sample mean (zero after centering).
#' @param lv_method Character. `"ml"` (default) uses the direct
#'   profile-likelihood one-factor fit; `"lavaan"` uses lavaan on the
#'   weighted moment matrix (identical solution; slower).
#' @param warm_start Optional list with elements `pi_L`, `lambda`, `psi`,
#'   `Omega` (and optionally `mu`) used as an additional, non-random start
#'   (e.g., the solution at a neighboring penalty value).
#' @param var_floor Numeric. A solution in which any component's implied item
#'   variance falls below `var_floor` times the pooled item variance is
#'   flagged as degenerate (spurious spike solution; unbounded likelihood)
#'   and is not retained when a non-degenerate start exists. Default `1e-3`.
#'
#' @return An object of class `"fnmm"` with, among others, `pi_L`, `mu`,
#'   `lambda`, `psi`, `Omega`, `pcor`, `gamma`, `loglik` (unpenalized, at the
#'   estimate), `pen_obj` (penalized objective at the estimate), `obj_trace`,
#'   `ll_trace`, `min_delta_obj` (monotonicity audit; should be >= 0 up to
#'   rounding), `n_iter`, `converged`, `n_params` (uniform convention:
#'   mixing proportion + J common-mean parameters (if estimated) + 2J factor
#'   parameters + J precision diagonal + numerically nonzero edges), `n_edges`,
#'   `AIC`, `BIC`, `ICL_BIC`, `N`, `J`, `rho`, `start_idx`, `start_type`,
#'   `degenerate` (logical flag) and `min_var_ratio`.
#'
#' @references
#' Green, P. J. (1990). On use of the EM algorithm for penalized likelihood
#' estimation. *Journal of the Royal Statistical Society: Series B*, *52*,
#' 443--452. Meng, X.-L., & Rubin, D. B. (1993). Maximum likelihood estimation
#' via the ECM algorithm: A general framework. *Biometrika*, *80*, 267--278.
#' Zhou, H., Pan, W., & Shen, X. (2009). Penalized model-based clustering with
#' unconstrained covariance matrices. *Electronic Journal of Statistics*, *3*,
#' 1473--1496.
#'
#' @seealso [fnmm()] for a one-call interface, [fnmm_rho_path()],
#'   [fnmm_rho_select()], [fnmm_select()], [fnmm_compare()],
#'   [fnmm_boot_se()], [fnmm_classify()], [fnmm_fit_typed()]
#'
#' @examples
#' data(fnmm_sim)          # 600 respondents, 9 items; true pi_L = 0.60
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 3, seed = 1,
#'                 verbose = FALSE)
#' fit
#' fit$pi_L                # estimated proportion in the factor component
#' head(fnmm_classify(fit))
#' fit$min_delta_obj       # monotonicity audit (>= 0 up to rounding)
#'
#' # Unpenalized (saturated) network component and fixed mean
#' fit0 <- fnmm_fit(fnmm_sim, rho = 0, mean = "fixed", n_starts = 2,
#'                  seed = 1, verbose = FALSE)
#' c(BIC_penalized = fit$BIC, BIC_saturated = fit0$BIC)
#' @export
fnmm_fit <- function(data, rho = 0.1, max_iter = 300, tol = 1e-5,
                     n_starts = 5, verbose = TRUE, seed = NULL,
                     mean = c("estimate", "fixed"),
                     lv_method = c("ml", "lavaan"),
                     warm_start = NULL, var_floor = 1e-3) {
  mean      <- match.arg(mean)
  lv_method <- match.arg(lv_method)
  data <- as.matrix(data)
  N    <- nrow(data)
  J    <- ncol(data)
  if (is.null(colnames(data))) colnames(data) <- paste0("y", seq_len(J))

  # Column-center; the common mean is then estimated (default) or fixed at 0.
  data_c <- scale(data, center = TRUE, scale = FALSE)
  attr(data_c, "scaled:center") <- NULL

  inits <- if (n_starts > 0) fnmm_init(data_c, n_starts = n_starts, seed = seed) else list()
  start_types <- rep("random", length(inits))
  if (!is.null(warm_start)) {
    ws <- warm_start
    if (is.null(ws$mu)) ws$mu <- rep(0, J)
    inits <- c(list(ws), inits)
    start_types <- c("warm", start_types)
  }
  if (length(inits) == 0) stop("No starts: set n_starts > 0 or supply warm_start.")

  best_fit <- NULL
  best_obj <- -Inf
  pooled_var <- apply(data_c, 2, stats::var)

  for (s in seq_along(inits)) {
    if (verbose) cat(sprintf("  [Start %d/%d (%s)]\n", s, length(inits), start_types[s]))

    pi_L   <- inits[[s]]$pi_L
    lambda <- inits[[s]]$lambda
    psi    <- inits[[s]]$psi
    Omega  <- inits[[s]]$Omega
    mu     <- if (mean == "estimate") inits[[s]]$mu else rep(0, J)

    obj_prev  <- -Inf
    converged <- FALSE
    degenerate <- FALSE
    n_iter    <- 0
    ll_trace  <- numeric(max_iter)
    obj_trace <- numeric(max_iter)
    gamma     <- NULL

    for (iter in seq_len(max_iter)) {
      n_iter <- iter
      # ---- E-step ----
      gamma <- .fnmm_estep(data_c, mu, pi_L, lambda, psi, Omega)
      if (anyNA(gamma$gamma_L) || anyNA(gamma$gamma_N)) {
        if (verbose) cat(sprintf("    iter %d: NA in gamma; aborting start.\n", iter))
        break
      }
      # ---- CM-step 1: mixing proportion ----
      pi_L <- .fnmm_mstep_pi(gamma)
      # ---- CM-step 2: common mean (A5) ----
      if (mean == "estimate") mu <- .fnmm_mstep_mu(data_c, gamma, lambda, psi, Omega)
      # ---- CM-step 3: factor component ----
      wt_L <- sum(gamma$gamma_L)
      if (!is.na(wt_L) && wt_L > J + 2) {
        lv_par <- .fnmm_mstep_lv(data_c, gamma$gamma_L, mu, J, method = lv_method,
                                 start = list(lambda = lambda, psi = psi))
        lambda <- lv_par$lambda
        psi    <- lv_par$psi
        if (isTRUE(lv_par$degenerate)) degenerate <- TRUE
      }
      # ---- CM-step 4: network component ----
      wt_N <- sum(gamma$gamma_N)
      if (!is.na(wt_N) && wt_N > J + 2) {
        Omega <- .fnmm_mstep_net(data_c, gamma$gamma_N, mu, rho = rho, N = N,
                                 Omega_prev = Omega)
        if (isTRUE(attr(Omega, "degenerate"))) degenerate <- TRUE
        attr(Omega, "degenerate") <- NULL
      }
      # ---- objective ----
      ll_curr  <- .fnmm_loglik(data_c, mu, pi_L, lambda, psi, Omega)
      obj_curr <- .fnmm_penobj(ll_curr, Omega, rho, N)
      ll_trace[iter]  <- ll_curr
      obj_trace[iter] <- obj_curr

      if (verbose && iter %% 10 == 0) {
        cat(sprintf("    iter %d: loglik = %.4f  pen.obj = %.4f\n", iter, ll_curr, obj_curr))
      }
      if (is.finite(obj_curr) && is.finite(obj_prev) &&
          abs(obj_curr - obj_prev) < tol) {
        converged <- TRUE
        break
      }
      obj_prev <- obj_curr
    }
    if (is.null(gamma)) next

    ll_trace  <- ll_trace[seq_len(n_iter)]
    obj_trace <- obj_trace[seq_len(n_iter)]
    # final E-step so that gamma corresponds to the returned parameters
    gamma    <- .fnmm_estep(data_c, mu, pi_L, lambda, psi, Omega)
    ll_final <- .fnmm_loglik(data_c, mu, pi_L, lambda, psi, Omega)
    obj_final <- .fnmm_penobj(ll_final, Omega, rho, N)
    n_edges  <- .count_edges(Omega)
    n_params <- 1 + (if (mean == "estimate") J else 0) + 2 * J + J + n_edges
    Sigma_N_hat <- tryCatch(solve(Omega), error = function(e) .make_pd(MASS::ginv(Omega)))
    min_var_ratio <- .min_var_ratio(list(.cfa_sigma(lambda, psi), Sigma_N_hat), pooled_var)
    degenerate <- degenerate || sum(gamma$gamma_L) <= J + 2 || sum(gamma$gamma_N) <= J + 2 ||
                  !is.finite(min_var_ratio) || min_var_ratio < var_floor
    # Retain the best start by the penalized objective among non-degenerate
    # solutions; a degenerate solution is kept only if no other exists.
    take <- is.finite(obj_final) && (
      is.null(best_fit) ||
      (!degenerate && best_fit$degenerate) ||
      (degenerate == best_fit$degenerate && obj_final > best_obj))
    if (take) {
      best_obj <- obj_final
      pcor <- .pcor_from_omega(Omega)
      colnames(pcor) <- rownames(pcor) <- colnames(data)
      gL  <- pmin(pmax(gamma$gamma_L, 1e-10), 1 - 1e-10)
      EN  <- -sum(gL * log(gL) + (1 - gL) * log(1 - gL))
      bic <- -2 * ll_final + log(N) * n_params
      best_fit <- list(
        pi_L      = pi_L,
        mu        = stats::setNames(mu, colnames(data)),
        lambda    = stats::setNames(lambda, colnames(data)),
        psi       = stats::setNames(psi,    colnames(data)),
        Omega     = Omega,
        pcor      = pcor,
        gamma     = gamma,
        loglik    = ll_final,
        pen_obj   = obj_final,
        penalty   = .fnmm_penalty(Omega, rho, N),
        ll_trace  = ll_trace,
        obj_trace = obj_trace,
        min_delta_obj = if (n_iter > 1) min(diff(obj_trace)) else NA_real_,
        n_iter    = n_iter,
        converged = converged,
        degenerate = degenerate,
        min_var_ratio = min_var_ratio,
        n_params  = n_params,
        n_edges   = n_edges,
        EN        = EN,
        N         = N,
        J         = J,
        rho       = rho,
        mean      = mean,
        lv_method = lv_method,
        colnames  = colnames(data),
        data      = data_c,
        start_idx = s,
        start_type = start_types[s],
        AIC       = -2 * ll_final + 2 * n_params,
        BIC       = bic,
        ICL_BIC   = bic + 2 * EN
      )
    }
  }

  if (is.null(best_fit)) {
    stop("All ECM starts failed. Check data scaling or increase n_starts.")
  }
  class(best_fit) <- "fnmm"

  if (verbose) {
    cat(sprintf(
      "\nBest start: %d (%s) | LogLik: %.4f | Pen.obj: %.4f | BIC: %.2f | Converged: %s | min d(obj): %.2e\n",
      best_fit$start_idx, best_fit$start_type, best_fit$loglik, best_fit$pen_obj,
      best_fit$BIC, best_fit$converged, best_fit$min_delta_obj))
  }
  best_fit
}
