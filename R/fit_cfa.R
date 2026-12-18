# ============================================================
# File:   fit_cfa.R
# Author: H.-T. Yu
# Desc:   Pure one-factor CFA via lavaan. Exported.
# ============================================================

#' Fit a One-Factor Confirmatory Factor Analysis Model
#'
#' Fits a one-factor CFA to item-response data using maximum likelihood
#' estimation via \pkg{lavaan}. Returns an object of class `"fnmm_cfa"`
#' with parameter estimates, standard errors, model-fit indices, and
#' information criteria. Intended as a baseline comparator for
#' [fnmm_fit()] and [fnmm_select()].
#'
#' @param data A numeric matrix or data frame (N x J). All columns are
#'   treated as observed indicators of a single common factor.
#'   Missing values are not currently supported; pass complete cases.
#' @param estimator Character. lavaan estimator string. Default `"ML"`.
#'   Use `"MLR"` for non-normality robustness, or `"WLSMV"` for
#'   ordinal indicators.
#' @param std.lv Logical. Fix the factor variance to 1.0 for identification.
#'   Default `TRUE`.
#' @param item_labels Optional named character vector mapping column names
#'   to human-readable labels for printing.
#' @param count_mean Logical. Count the J mean parameters in `n_params`
#'   (uniform convention of the manuscript). Default `TRUE`.
#' @param ... Additional arguments passed to [lavaan::cfa()].
#'
#' @return An object of class `"fnmm_cfa"`, a named list containing:
#'   \describe{
#'     \item{`lambda`}{J-vector of factor loadings.}
#'     \item{`psi`}{J-vector of residual variances.}
#'     \item{`lambda_se`}{J-vector of loading standard errors.}
#'     \item{`psi_se`}{J-vector of residual variance standard errors.}
#'     \item{`loglik`}{Scalar log-likelihood.}
#'     \item{`AIC`, `BIC`}{Information criteria.}
#'     \item{`n_params`}{Number of free parameters.}
#'     \item{`fit_indices`}{Data frame with CFI, TLI, RMSEA, SRMR,
#'       chi-squared, df, and p-value.}
#'     \item{`Sigma_hat`}{J x J model-implied covariance matrix.}
#'     \item{`lavaan_fit`}{The raw `lavaan` fit object.}
#'     \item{`item_names`}{Character vector of indicator names.}
#'     \item{`N`, `J`}{Sample size and number of indicators.}
#'     \item{`estimator`}{Estimator used.}
#'     \item{`converged`}{Logical convergence flag.}
#'   }
#'
#' @seealso [fit_ggm()], [fnmm_fit()], [fnmm_select()]
#'
#' @references
#' Rosseel, Y. (2012). lavaan: An R package for structural equation modeling.
#' *Journal of Statistical Software*, *48*(2), 1--36.
#' \doi{10.18637/jss.v048.i02}
#'
#' @examples
#' data(fnmm_sim)
#' cfa <- fit_cfa(fnmm_sim)
#' cfa
#' coef(cfa)$lambda
#' BIC(cfa)
#' @export
fit_cfa <- function(data, estimator = "ML", std.lv = TRUE,
                    item_labels = NULL, count_mean = TRUE, ...) {
  data       <- as.matrix(data)
  N          <- nrow(data)
  J          <- ncol(data)
  item_names <- colnames(data)
  if (is.null(item_names)) {
    item_names  <- paste0("y", seq_len(J))
    colnames(data) <- item_names
  }

  model_syn <- paste0("f =~ ", paste(item_names, collapse = " + "))

  fit <- tryCatch(
    lavaan::cfa(
      model     = model_syn,
      data      = as.data.frame(data),
      estimator = estimator,
      std.lv    = std.lv,
      warn      = FALSE,
      ...
    ),
    error = function(e) {
      stop(sprintf("lavaan::cfa() failed: %s", conditionMessage(e)))
    }
  )

  converged <- lavaan::lavInspect(fit, "converged")
  params    <- lavaan::parameterestimates(fit)

  lam_df <- params[params$op == "=~", ]
  psi_df <- params[params$op == "~~" & params$lhs %in% item_names, ]

  idx_lam <- match(item_names, lam_df$rhs)
  idx_psi <- match(item_names, psi_df$lhs)

  lambda    <- lam_df$est[idx_lam]
  lambda_se <- lam_df$se[idx_lam]
  psi_vec   <- psi_df$est[idx_psi]
  psi_se    <- psi_df$se[idx_psi]

  names(lambda)    <- item_names
  names(lambda_se) <- item_names
  names(psi_vec)   <- item_names
  names(psi_se)    <- item_names

  Sigma_hat <- .cfa_sigma(lambda, psi_vec)
  rownames(Sigma_hat) <- colnames(Sigma_hat) <- item_names

  fi <- lavaan::fitmeasures(fit, c("cfi", "tli", "rmsea", "srmr",
                                    "chisq", "df", "pvalue",
                                    "aic", "bic", "logl", "npar"))
  # Uniform parameter-counting convention (v1.1.0): the J mean parameters
  # are counted for every common-mean model, so n_params = 2J + J.
  npar_u <- unname(fi["npar"]) + (if (count_mean) J else 0)
  ll_u   <- unname(fi["logl"])

  fit_indices <- data.frame(
    CFI    = round(fi["cfi"],    3),
    TLI    = round(fi["tli"],    3),
    RMSEA  = round(fi["rmsea"],  3),
    SRMR   = round(fi["srmr"],   3),
    chi_sq = round(fi["chisq"],  2),
    df     = fi["df"],
    p_val  = round(fi["pvalue"], 4),
    row.names = NULL
  )

  structure(
    list(
      lambda      = lambda,
      psi         = psi_vec,
      lambda_se   = lambda_se,
      psi_se      = psi_se,
      loglik      = ll_u,
      AIC         = -2 * ll_u + 2 * npar_u,
      BIC         = -2 * ll_u + log(N) * npar_u,
      n_params    = npar_u,
      fit_indices = fit_indices,
      Sigma_hat   = Sigma_hat,
      lavaan_fit  = fit,
      item_names  = item_names,
      item_labels = item_labels,
      N           = N,
      J           = J,
      estimator   = estimator,
      converged   = converged
    ),
    class = "fnmm_cfa"
  )
}


# ---------- S3 methods for "fnmm_cfa" ----------------------------------------

#' @export
print.fnmm_cfa <- function(x, ...) {
  cat("====================================================\n")
  cat("Pure CFA (One-Factor Model)\n")
  cat("====================================================\n")
  cat(sprintf("  Observations: %d  |  Indicators: %d\n", x$N, x$J))
  cat(sprintf("  Estimator:    %s  |  Converged: %s\n",
              x$estimator, if (x$converged) "YES" else "NO"))
  cat(sprintf("  Log-lik: %.4f  |  AIC: %.2f  |  BIC: %.2f\n",
              x$loglik, x$AIC, x$BIC))
  cat("  Fit Indices:\n")
  cat(sprintf("    CFI = %.3f  TLI = %.3f  RMSEA = %.3f  SRMR = %.3f\n",
              x$fit_indices$CFI, x$fit_indices$TLI,
              x$fit_indices$RMSEA, x$fit_indices$SRMR))
  cat(sprintf("    chi-sq(%d) = %.2f, p = %.4f\n",
              x$fit_indices$df, x$fit_indices$chi_sq, x$fit_indices$p_val))
  cat("  Factor Loadings:\n")
  df <- data.frame(
    Item   = x$item_names,
    Lambda = round(x$lambda, 4),
    SE     = round(x$lambda_se, 4),
    Psi    = round(x$psi, 4),
    Psi_SE = round(x$psi_se, 4)
  )
  print(df, row.names = FALSE)
  invisible(x)
}

#' @export
summary.fnmm_cfa <- function(object, ...) print.fnmm_cfa(object, ...)

#' @export
coef.fnmm_cfa <- function(object, ...) {
  list(lambda = object$lambda, psi = object$psi)
}

#' @export
logLik.fnmm_cfa <- function(object, ...) {
  structure(object$loglik, df = object$n_params, nobs = object$N, class = "logLik")
}

#' @export
AIC.fnmm_cfa <- function(object, ...) object$AIC

#' @export
BIC.fnmm_cfa <- function(object, ...) object$BIC
