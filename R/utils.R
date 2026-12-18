# ============================================================
# File:   utils.R
# Author: H.-T. Yu
# Desc:   Internal helper functions -- not exported.
#         v1.1.0: penalized objective, common-mean CM-step, weighted
#         moments about the common mean, fixed-scale glasso penalty,
#         direct weighted-ML one-factor M-step (profile likelihood),
#         uniform parameter counting (|omega| > 1e-8 edges; mean counted).
# ============================================================

# Numerically stable log with floor to avoid -Inf.
.safe_log <- function(x, floor_val = 1e-300) {
  log(pmax(x, floor_val))
}

# Posterior-weighted second-moment matrix about a given mean vector mu.
# weights: N-vector of posterior probabilities (not necessarily summing to 1).
# Returns  sum_i w_i (y_i - mu)(y_i - mu)' / sum_i w_i.
.weighted_moment <- function(data, weights, mu) {
  w  <- weights / sum(weights)
  Xc <- sweep(data, 2, mu, "-")
  S  <- crossprod(Xc * w, Xc)
  (S + t(S)) / 2
}

# Backward-compatible wrapper (v1.0.0 centered on the component-weighted mean;
# retained only for external code that may call it; not used by the EM).
.weighted_cov <- function(data, weights) {
  w    <- weights / sum(weights)
  mu_w <- colSums(data * w)
  .weighted_moment(data, weights, mu_w)
}

# Model-implied covariance from one-factor CFA parameters.
.cfa_sigma <- function(lambda, psi) {
  Sigma <- tcrossprod(lambda) + diag(psi, length(psi))
  (Sigma + t(Sigma)) / 2
}

# Nudge a matrix to positive definiteness via eigenvalue correction.
# Only alters the matrix when its smallest eigenvalue is below tol, so that
# exact zeros produced by the graphical lasso are preserved otherwise.
.make_pd <- function(M, tol = 1e-6) {
  M <- (M + t(M)) / 2
  eig <- eigen(M, symmetric = TRUE)
  if (min(eig$values) >= tol) return(M)
  eig$values <- pmax(eig$values, tol)
  M_pd <- eig$vectors %*% diag(eig$values, length(eig$values)) %*% t(eig$vectors)
  (M_pd + t(M_pd)) / 2
}

# Compute partial correlations from a precision matrix.
.pcor_from_omega <- function(Omega) {
  D    <- diag(1 / sqrt(diag(Omega)), nrow(Omega))
  Pcor <- -D %*% Omega %*% D
  diag(Pcor) <- 1
  Pcor
}

# Circular layout coordinates for J nodes (for GGM panel geometry).
.circle_layout <- function(J, r = 1) {
  theta <- seq(pi / 2, pi / 2 + 2 * pi - 2 * pi / J, length.out = J)
  cbind(x = r * cos(theta), y = r * sin(theta))
}

# Edge count under the manuscript's uniform convention: |omega_jk| > thr.
.count_edges <- function(Omega, thr = 1e-8) {
  sum(abs(Omega[upper.tri(Omega)]) > thr)
}

# Safe glasso wrapper: returns NULL on failure rather than stopping.
# rho = 0 is handled analytically (unpenalized precision = inverse of S).
.glasso_safe <- function(S, rho, penalize.diagonal = FALSE) {
  S_pd <- (S + t(S)) / 2
  if (rho <= 0) {
    wi <- tryCatch(solve(S_pd), error = function(e) NULL)
    if (is.null(wi)) return(NULL)
    return(list(wi = (wi + t(wi)) / 2, w = S_pd))
  }
  tryCatch(
    glasso::glasso(S_pd, rho = rho, penalize.diagonal = penalize.diagonal,
                   thr = 1e-8, maxit = 1e4),
    error = function(e) NULL
  )
}

# Omega-block of the penalized Q-function (up to constants):
#   (N_N/2)[log|Omega| - tr(S Omega)] - N rho sum_{j<k}|omega_jk|
.q_net_block <- function(Omega, S, N_N, rho, N) {
  ld <- tryCatch(determinant(Omega, logarithm = TRUE)$modulus[1], error = function(e) NA_real_)
  if (!is.finite(ld)) return(-Inf)
  (N_N / 2) * (ld - sum(S * Omega)) - N * rho * sum(abs(Omega[upper.tri(Omega)]))
}

# ---------------------------------------------------------------------------
# Densities and E-step (common mean mu)
# ---------------------------------------------------------------------------

# Density of the LV component: MVN(mu, Lambda*Lambda' + Psi).
.compute_lv_density <- function(data, mu, lambda, psi) {
  Sigma_L <- .make_pd(.cfa_sigma(lambda, psi))
  dens <- mvtnorm::dmvnorm(data, mean = mu, sigma = Sigma_L)
  pmax(dens, .Machine$double.xmin)
}

# Density of the GGM component: MVN(mu, Omega^{-1}).
.compute_net_density <- function(data, mu, Omega) {
  Sigma_N <- tryCatch(
    solve(Omega),
    error = function(e) .make_pd(MASS::ginv(Omega))
  )
  Sigma_N <- .make_pd(Sigma_N)
  dens <- mvtnorm::dmvnorm(data, mean = mu, sigma = Sigma_N)
  pmax(dens, .Machine$double.xmin)
}

# Internal E-step: posterior responsibilities (log-sum-exp stabilised).
.fnmm_estep <- function(data, mu, pi_L, lambda, psi, Omega) {
  f_L    <- .compute_lv_density(data, mu, lambda, psi)
  f_N    <- .compute_net_density(data, mu, Omega)
  log_wL <- log(pi_L)       + .safe_log(f_L)
  log_wN <- log(1 - pi_L)   + .safe_log(f_N)
  log_max <- pmax(log_wL, log_wN)
  log_sum <- log_max + log(exp(log_wL - log_max) + exp(log_wN - log_max))
  gamma_L <- pmin(pmax(exp(log_wL - log_sum), 1e-10), 1 - 1e-10)
  list(gamma_L = gamma_L, gamma_N = 1 - gamma_L)
}

# Observed-data log-likelihood.
.fnmm_loglik <- function(data, mu, pi_L, lambda, psi, Omega) {
  f_L  <- .compute_lv_density(data, mu, lambda, psi)
  f_N  <- .compute_net_density(data, mu, Omega)
  sum(.safe_log(pi_L * f_L + (1 - pi_L) * f_N))
}

# Penalty term of the objective: N * rho * sum_{j<k} |omega_jk|.
.fnmm_penalty <- function(Omega, rho, N) {
  N * rho * sum(abs(Omega[upper.tri(Omega)]))
}

# Penalized observed-data objective l_rho(theta) = l(theta) - N rho sum_{j<k}|omega_jk|.
.fnmm_penobj <- function(loglik, Omega, rho, N) {
  loglik - .fnmm_penalty(Omega, rho, N)
}

# ---------------------------------------------------------------------------
# CM-steps
# ---------------------------------------------------------------------------

# CM-step for pi_L.
.fnmm_mstep_pi <- function(gamma) {
  pmin(pmax(mean(gamma$gamma_L), 0.01), 0.99)
}

# CM-step for the common mean (assumption A5): precision-weighted mean.
#   mu = [N_L Sigma_L^{-1} + N_N Omega]^{-1} [Sigma_L^{-1} sum_i g_iL y_i + Omega sum_i g_iN y_i]
.fnmm_mstep_mu <- function(data, gamma, lambda, psi, Omega) {
  Sigma_L <- .make_pd(.cfa_sigma(lambda, psi))
  SLi     <- tryCatch(solve(Sigma_L), error = function(e) .make_pd(MASS::ginv(Sigma_L)))
  N_L <- sum(gamma$gamma_L); N_N <- sum(gamma$gamma_N)
  A   <- N_L * SLi + N_N * Omega
  b   <- SLi %*% colSums(data * gamma$gamma_L) + Omega %*% colSums(data * gamma$gamma_N)
  mu  <- tryCatch(as.numeric(solve(A, b)), error = function(e) NULL)
  if (is.null(mu) || anyNA(mu)) mu <- colMeans(data)
  mu
}

# Direct weighted-ML one-factor fit by profile likelihood (Joreskog, 1967).
# Minimizes F(psi) = sum_{j>=2} (theta_j - log theta_j - 1) [+ the first term
# when theta_1 <= 1] over log(psi), where theta are the eigenvalues of
# Psi^{-1/2} S Psi^{-1/2}; the loading vector is obtained in closed form from
# the leading eigenpair. Analytic gradient: dF/dlog(psi_j) = psi_j [Sigma^{-1}(Sigma - S)Sigma^{-1}]_jj.
# Returns NULL on failure.
.ml_onefactor <- function(S, start_psi = NULL, psi_lower = 1e-3, maxit = 200) {
  J <- ncol(S)
  d <- diag(S)
  if (any(d <= 0)) return(NULL)
  lam_of_psi <- function(psi) {
    sq <- 1 / sqrt(psi)
    M  <- S * tcrossprod(sq)
    e  <- eigen(M, symmetric = TRUE)
    th1 <- e$values[1]
    if (th1 <= 1) return(rep(0, J))
    sqrt(psi) * e$vectors[, 1] * sqrt(th1 - 1)
  }
  fobj <- function(u) {
    psi <- exp(u)
    sq  <- 1 / sqrt(psi)
    th  <- eigen(S * tcrossprod(sq), symmetric = TRUE, only.values = TRUE)$values
    th  <- pmax(th, 1e-12)
    if (th[1] > 1) sum(th[-1] - log(th[-1]) - 1) else sum(th - log(th) - 1)
  }
  fgrad <- function(u) {
    psi <- exp(u)
    lam <- lam_of_psi(psi)
    Sig <- tcrossprod(lam) + diag(psi, J)
    Si  <- tryCatch(solve(Sig), error = function(e) NULL)
    if (is.null(Si)) return(rep(0, J))
    G <- Si %*% (Sig - S) %*% Si
    psi * diag(G)
  }
  if (is.null(start_psi)) {
    # principal-axis start
    e <- eigen(S, symmetric = TRUE)
    lam0 <- sqrt(max(e$values[1], 1e-6)) * e$vectors[, 1]
    start_psi <- pmax(d - lam0^2, 0.1 * d)
  }
  start_psi <- pmin(pmax(start_psi, psi_lower * d), 2 * d)
  u0 <- log(start_psi)
  o <- tryCatch(
    stats::optim(u0, fobj, fgrad, method = "L-BFGS-B",
                 lower = log(psi_lower * d), upper = log(2 * d),
                 control = list(maxit = maxit, factr = 1e5)),
    error = function(e) NULL)
  if (is.null(o)) return(NULL)
  # never return a solution worse than the start (keeps the GEM property)
  u <- if (is.finite(o$value) && o$value <= fobj(u0)) o$par else u0
  psi <- exp(u)
  lam <- lam_of_psi(psi)
  if (sum(lam) < 0) lam <- -lam
  list(lambda = lam, psi = psi, value = fobj(u), converged = !is.null(o) && o$convergence == 0)
}

# CM-step for the factor component. The complete-data weighted log-likelihood
# depends on the data only through the posterior-weighted second-moment matrix
# about the common mean; the one-factor ML solution for that matrix is the
# exact conditional maximizer.
#   method = "ml"     : direct profile-likelihood fit (default, fast, warm-started)
#   method = "lavaan" : lavaan::cfa on sample.cov (sample.cov.rescale = FALSE)
.fnmm_mstep_lv <- function(data, gamma_L, mu, J, method = c("ml", "lavaan"),
                           start = NULL) {
  method <- match.arg(method)
  item_names <- colnames(data)
  if (is.null(item_names)) item_names <- paste0("y", seq_len(J))
  S_w <- .weighted_moment(data, gamma_L, mu)
  dimnames(S_w) <- list(item_names, item_names)
  ev <- tryCatch(min(eigen(S_w, symmetric = TRUE, only.values = TRUE)$values),
                 error = function(e) NA_real_)
  if ((!is.finite(ev) || ev < 1e-8) && !is.null(start)) {
    return(list(lambda = start$lambda, psi = start$psi, degenerate = TRUE))
  }

  if (method == "ml") {
    fit <- .ml_onefactor(S_w, start_psi = if (!is.null(start)) start$psi else NULL)
    if (!is.null(fit)) {
      # Generalized-EM safeguard: keep the previous (lambda, psi) if the new
      # solution does not increase the factor block of the Q-function.
      if (!is.null(start)) {
        qb <- function(l, p) { Sg <- .cfa_sigma(l, p)
          ld <- tryCatch(determinant(Sg, logarithm = TRUE)$modulus[1], error = function(e) NA_real_)
          if (!is.finite(ld)) return(-Inf)
          -(ld + sum(diag(solve(Sg, S_w)))) }
        if (qb(fit$lambda, fit$psi) < qb(start$lambda, start$psi)) return(list(lambda = start$lambda, psi = start$psi))
      }
      return(list(lambda = fit$lambda, psi = fit$psi))
    }
  } else {
    model_syn <- paste0("f =~ ", paste(item_names, collapse = " + "))
    n_eff <- max(round(sum(gamma_L)), J + 5L)
    fit <- tryCatch(
      lavaan::cfa(model_syn, sample.cov = S_w, sample.nobs = n_eff,
                  sample.cov.rescale = FALSE,
                  estimator = "ML", std.lv = TRUE, warn = FALSE),
      error = function(e) NULL)
    if (!is.null(fit) && isTRUE(lavaan::lavInspect(fit, "converged"))) {
      params  <- lavaan::parameterestimates(fit)
      lam_df  <- params[params$op == "=~", ]
      psi_df  <- params[params$op == "~~" & params$lhs %in% item_names, ]
      lambda  <- lam_df$est[match(item_names, lam_df$rhs)]
      psi_vec <- psi_df$est[match(item_names, psi_df$lhs)]
      if (!anyNA(lambda) && !anyNA(psi_vec)) {
        if (sum(lambda) < 0) lambda <- -lambda
        return(list(lambda = lambda, psi = pmax(psi_vec, 1e-3)))
      }
    }
  }
  # Fallback (never expected): keep the current values if supplied, else
  # a principal-axis approximation.
  if (!is.null(start)) return(list(lambda = start$lambda, psi = start$psi))
  eig    <- eigen(S_w, symmetric = TRUE)
  lambda <- sqrt(pmax(eig$values[1], 0)) * eig$vectors[, 1]
  if (sum(lambda) < 0) lambda <- -lambda
  psi    <- pmax(diag(S_w) - lambda^2, 0.01)
  list(lambda = lambda, psi = psi)
}

# CM-step for the network component via the graphical lasso with the penalty
# rescaled to the fixed objective: glasso(S_N, rho * N / N_N) solves
#   max (N_N/2)[log|Omega| - tr(S_N Omega)] - N rho sum_{j<k} |omega_jk|.
# Degeneracy rule: if the weighted moment matrix is numerically singular
# (a component collapsing onto a lower-dimensional subset of respondents, the
# unbounded-likelihood degeneracy of Gaussian mixtures), the update is skipped
# and the previous precision matrix is kept, which leaves the Q-function
# unchanged for this block (monotonicity preserved) and sets the attribute
# "degenerate" so that the fit can be flagged.
.fnmm_mstep_net <- function(data, gamma_N, mu, rho, N = nrow(data),
                            Omega_prev = NULL) {
  N_N <- sum(gamma_N)
  S_w <- .weighted_moment(data, gamma_N, mu)
  ev  <- tryCatch(min(eigen(S_w, symmetric = TRUE, only.values = TRUE)$values),
                  error = function(e) NA_real_)
  if (!is.finite(ev) || ev < 1e-8) {
    res <- if (!is.null(Omega_prev)) Omega_prev else diag(1 / pmax(diag(S_w), 0.01), nrow(S_w))
    attr(res, "degenerate") <- TRUE
    return(res)
  }
  rho_eff <- rho * N / N_N
  gl_fit <- .glasso_safe(S_w, rho = rho_eff)
  if (is.null(gl_fit)) {
    res <- if (!is.null(Omega_prev)) Omega_prev else diag(1 / pmax(diag(S_w), 0.01), nrow(S_w))
    attr(res, "degenerate") <- TRUE
    return(res)
  }
  Om <- (gl_fit$wi + t(gl_fit$wi)) / 2
  # Generalized-EM safeguard: the coordinate-descent solution is numerical;
  # keep the previous precision matrix if the new one does not increase the
  # Omega-block of the penalized Q-function (never decreases the objective).
  if (!is.null(Omega_prev)) {
    q_new <- .q_net_block(Om, S_w, N_N, rho, N)
    q_old <- .q_net_block(Omega_prev, S_w, N_N, rho, N)
    if (is.finite(q_old) && q_new < q_old) Om <- Omega_prev
  }
  attr(Om, "degenerate") <- FALSE
  Om
}


# Spurious-solution check (unbounded-likelihood pathology of Gaussian mixtures):
# the smallest implied item variance of any component, relative to the pooled
# item variance. Solutions with a ratio below `var_floor` (default 0.05) are
# flagged as degenerate: a component has collapsed onto respondents sharing
# (near-)identical responses on an item (McLachlan & Peel, 2000, Section 3.10;
# Hathaway, 1985).
.min_var_ratio <- function(Sigma_list, pooled_var) {
  r <- vapply(Sigma_list, function(S) min(diag(S) / pooled_var), numeric(1))
  min(r)
}
