# ============================================================
# File:   fnmm_inference.R
# Author: H.-T. Yu
# Desc:   Post-estimation: classification, entropy, ICL-BIC,
#         parametric bootstrap standard errors.
# ============================================================

#' Classify Respondents into FNMM Components
#'
#' Assigns each respondent to the LV or Network component by the maximum
#' posterior rule: respondents with gamma_L >= 0.5 are assigned to the LV
#' component; all others to the Network component.
#'
#' @param fit An object of class `"fnmm"` returned by [fnmm_fit()].
#'
#' @return A data frame with N rows and four columns:
#'   \describe{
#'     \item{`id`}{Respondent index (1 to N).}
#'     \item{`gamma_L`}{Posterior probability of belonging to the LV
#'       component.}
#'     \item{`gamma_N`}{Posterior probability of belonging to the Network
#'       component (= 1 - gamma_L).}
#'     \item{`class`}{Factor with levels `"LV"` and `"Network"`.}
#'   }
#'
#' @seealso [fnmm_entropy()], [fnmm_table_classification()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' cls <- fnmm_classify(fit)
#' head(cls)
#' table(cls$class)
#' @export
fnmm_classify <- function(fit) {
  stopifnot(inherits(fit, "fnmm"))
  gamma_L <- fit$gamma$gamma_L
  gamma_N <- fit$gamma$gamma_N
  data.frame(
    id      = seq_along(gamma_L),
    gamma_L = gamma_L,
    gamma_N = gamma_N,
    class   = factor(ifelse(gamma_L >= 0.5, "LV", "Network"),
                     levels = c("LV", "Network"))
  )
}


#' Compute Posterior Entropy for FNMM Component Assignments
#'
#' Computes per-respondent and mean posterior entropy of the component
#' membership distribution. Higher entropy indicates greater classification
#' uncertainty. An overall H_bar > 0.20 warrants caution; H_bar > 0.35
#' suggests the mixture may be weakly identified.
#'
#' @param fit An object of class `"fnmm"` returned by [fnmm_fit()].
#'
#' @return A named list containing:
#'   \describe{
#'     \item{`H_i`}{N-vector of per-respondent posterior entropy values.}
#'     \item{`H_bar`}{Mean posterior entropy (scalar).}
#'     \item{`H_max`}{Maximum possible entropy = log(2).}
#'     \item{`relative_H`}{H_bar / H_max.}
#'     \item{`n_confident_LV`}{Number of respondents with gamma_L > 0.85.}
#'     \item{`n_confident_Net`}{Number of respondents with gamma_L < 0.15.}
#'     \item{`n_ambiguous`}{Number of respondents with
#'       0.15 <= gamma_L <= 0.85.}
#'   }
#'
#' @seealso [fnmm_classify()], [fnmm_iclbic()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' ent <- fnmm_entropy(fit)
#' ent$H_bar
#' ent$relative_H
#' @export
fnmm_entropy <- function(fit) {
  stopifnot(inherits(fit, "fnmm"))
  gL <- pmin(pmax(fit$gamma$gamma_L, 1e-10), 1 - 1e-10)
  gN <- 1 - gL
  H_i  <- -(gL * log(gL) + gN * log(gN))
  H_bar <- mean(H_i)
  H_max <- log(2)
  list(
    H_i             = H_i,
    H_bar           = H_bar,
    H_max           = H_max,
    relative_H      = H_bar / H_max,
    n_confident_LV  = sum(fit$gamma$gamma_L > 0.85),
    n_confident_Net = sum(fit$gamma$gamma_L < 0.15),
    n_ambiguous     = sum(fit$gamma$gamma_L >= 0.15 &
                            fit$gamma$gamma_L <= 0.85)
  )
}


#' Compute the Integrated Completed-Data BIC (ICL-BIC)
#'
#' Computes the ICL-BIC (Biernacki, Celeux, & Govaert, 2000), which
#' penalizes the standard BIC by twice the mean posterior entropy.
#' ICL-BIC favors solutions with well-separated components.
#'
#' @param fit An object of class `"fnmm"` returned by [fnmm_fit()].
#'
#' @return Scalar ICL-BIC value.
#'
#' @references
#' Biernacki, C., Celeux, G., & Govaert, G. (2000). Assessing a mixture
#' model for clustering with the integrated completed likelihood.
#' *IEEE Transactions on Pattern Analysis and Machine Intelligence*,
#' *22*(7), 719--725. \doi{10.1109/34.865189}
#'
#' @seealso [fnmm_entropy()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' fnmm_iclbic(fit)
#' c(BIC = fit$BIC, ICL_BIC = fit$ICL_BIC)
#' @export
fnmm_iclbic <- function(fit) {
  stopifnot(inherits(fit, "fnmm"))
  gL  <- pmin(pmax(fit$gamma$gamma_L, 1e-10), 1 - 1e-10)
  # Classification entropy EN >= 0; ICL-BIC = BIC + 2 EN.
  EN  <- -sum(gL * log(gL) + (1 - gL) * log(1 - gL))
  fit$BIC + 2 * EN
}


#' Estimate Bootstrap Standard Errors for FNMM Parameters
#'
#' Estimates standard errors and 95% percentile confidence intervals for
#' pi_L, factor loadings, and residual variances via a parametric
#' bootstrap. Synthetic datasets are generated from the fitted model
#' parameters, and the FNMM is re-estimated on each replicate. The two
#' components are of different types (one-factor versus network), so the
#' likelihood has no label-switching symmetry and pi_L is recorded exactly
#' as estimated, without folding estimates onto the side of 0.5 on which
#' the fitted value lies.
#'
#' @param fit An object of class `"fnmm"` returned by [fnmm_fit()].
#' @param data The N x J data matrix originally used to fit `fit`.
#' @param B Integer. Number of bootstrap replications. Default `200`.
#'   Use `B >= 500` for publication-quality results; `B = 50` is
#'   reasonable for exploration.
#' @param seed Optional integer random seed.
#' @param n_starts Integer. Random starts added to the warm start at the
#'   fitted solution in each bootstrap fit. Default `1`.
#' @param verbose Logical. Report progress every 50 replications. Default
#'   `TRUE`.
#'
#' @return A named list containing:
#'   \describe{
#'     \item{`se_pi_L`}{Bootstrap standard error for pi_L.}
#'     \item{`se_lambda`}{J-vector of bootstrap SEs for factor loadings.}
#'     \item{`se_psi`}{J-vector of bootstrap SEs for residual variances.}
#'     \item{`ci_pi_L`}{Length-2 vector: 2.5th and 97.5th percentiles
#'       of the bootstrap pi_L distribution.}
#'     \item{`ci_lambda`}{2 x J matrix: percentile CI bounds for each
#'       loading (rows = lower/upper).}
#'     \item{`boot_pi_L`}{Vector of valid bootstrap pi_L estimates.}
#'     \item{`boot_lambda`}{B_valid x J matrix of bootstrap loading
#'       estimates.}
#'     \item{`boot_psi`}{B_valid x J matrix of bootstrap psi estimates.}
#'     \item{`B_valid`}{Number of successful bootstrap replications.}
#'   }
#'
#' @seealso [fnmm_fit()], [fnmm_table_params()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' boot <- fnmm_boot_se(fit, fnmm_sim, B = 5, seed = 1, verbose = FALSE)
#' boot$se_pi_L
#' boot$ci_pi_L
#' # use B >= 500 (the article used B = 1000) for reported results
#' @export
fnmm_boot_se <- function(fit, data, B = 200, seed = NULL, n_starts = 1,
                         verbose = TRUE) {
  stopifnot(inherits(fit, "fnmm"))
  if (!is.null(seed)) set.seed(seed)
  data <- as.matrix(data)
  N    <- nrow(data)
  J    <- ncol(data)
  if (is.null(colnames(data))) colnames(data) <- fit$colnames
  mu_fit <- if (!is.null(fit$mu)) as.numeric(fit$mu) else rep(0, J)
  mean_opt <- if (!is.null(fit$mean)) fit$mean else "estimate"
  lv_opt   <- if (!is.null(fit$lv_method)) fit$lv_method else "ml"

  Sigma_L <- .make_pd(.cfa_sigma(fit$lambda, fit$psi))
  Sigma_N <- tryCatch(
    solve(fit$Omega),
    error = function(e) .make_pd(MASS::ginv(fit$Omega))
  )
  Sigma_N <- .make_pd(Sigma_N)

  boot_pi  <- numeric(B)
  boot_lam <- matrix(NA_real_, B, J)
  boot_psi <- matrix(NA_real_, B, J)

  if (verbose) cat(sprintf("Parametric bootstrap (B = %d)...\n", B))
  for (b in seq_len(B)) {
    if (verbose && b %% 50 == 0) cat(sprintf("  Rep %d / %d\n", b, B))
    z_b   <- stats::rbinom(N, 1, fit$pi_L)
    n_lv  <- sum(z_b)
    n_net <- N - n_lv
    y_lv  <- if (n_lv  > 0) mvtnorm::rmvnorm(n_lv,  mean = mu_fit, sigma = Sigma_L) else
                               matrix(nrow = 0, ncol = J)
    y_net <- if (n_net > 0) mvtnorm::rmvnorm(n_net, mean = mu_fit, sigma = Sigma_N) else
                               matrix(nrow = 0, ncol = J)
    y_b   <- rbind(y_lv, y_net)[sample(N), , drop = FALSE]
    colnames(y_b) <- colnames(data)

    # Warm start at the fitted solution plus n_starts random starts; the
    # best penalized objective is retained (same estimator as the primary fit).
    fit_b <- tryCatch(
      fnmm_fit(y_b, rho = fit$rho, max_iter = 300, tol = 1e-5,
               n_starts = n_starts, verbose = FALSE, mean = mean_opt,
               lv_method = lv_opt,
               warm_start = list(pi_L = fit$pi_L, lambda = fit$lambda,
                                 psi = fit$psi, Omega = fit$Omega, mu = rep(0, J))),
      error = function(e) NULL
    )
    if (!is.null(fit_b)) {
      # Typed components: no label alignment (see Description).
      boot_pi[b] <- fit_b$pi_L
      boot_lam[b, ] <- fit_b$lambda
      boot_psi[b, ] <- fit_b$psi
    } else {
      boot_pi[b]    <- NA_real_
      boot_lam[b, ] <- NA_real_
      boot_psi[b, ] <- NA_real_
    }
  }

  valid <- !is.na(boot_pi)
  if (verbose) cat(sprintf("  Valid reps: %d / %d\n", sum(valid), B))

  list(
    se_pi_L     = stats::sd(boot_pi[valid]),
    se_lambda   = apply(boot_lam[valid, , drop = FALSE], 2, stats::sd),
    se_psi      = apply(boot_psi[valid, , drop = FALSE], 2, stats::sd),
    ci_pi_L     = stats::quantile(boot_pi[valid], c(0.025, 0.975),
                                   na.rm = TRUE),
    ci_lambda   = apply(boot_lam[valid, , drop = FALSE], 2,
                        stats::quantile, probs = c(0.025, 0.975),
                        na.rm = TRUE),
    boot_pi_L   = boot_pi[valid],
    boot_lambda = boot_lam[valid, , drop = FALSE],
    boot_psi    = boot_psi[valid, , drop = FALSE],
    B_valid     = sum(valid)
  )
}
