# ============================================================
# File:   fnmm_tables.R
# Author: H.-T. Yu
# Desc:   Manuscript-ready table construction functions.
# ============================================================

#' Build a Parameter Table for the FNMM LV Component
#'
#' Constructs a data frame of factor loadings, residual variances, and
#' (optionally) bootstrap standard errors and 95% confidence intervals
#' for direct inclusion in manuscripts.
#'
#' @param fit An object of class `"fnmm"` returned by [fnmm_fit()].
#' @param boot_res Optional. Output of [fnmm_boot_se()]. When provided,
#'   SE and 95% CI columns are appended.
#' @param labels Optional named character vector of human-readable item
#'   labels. Names should match `fit$colnames`.
#'
#' @return A data frame with columns `Item`, `Label`, `Lambda`, `Psi`,
#'   and (if `boot_res` is not `NULL`) `Lambda_SE`, `Lambda_CI_L`,
#'   `Lambda_CI_U`, `Psi_SE`. Attributes `pi_L`, `pi_L_SE`, and
#'   `pi_L_CI` carry the mixing proportion estimates.
#'
#' @seealso [fnmm_boot_se()], [fnmm_table_network()],
#'   [fnmm_table_classification()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' fnmm_table_params(fit)
#' @export
fnmm_table_params <- function(fit, boot_res = NULL, labels = NULL) {
  stopifnot(inherits(fit, "fnmm"))
  item_names <- fit$colnames
  label_col  <- if (!is.null(labels)) {
    if (is.null(names(labels))) labels else labels[item_names]
  } else item_names

  df <- data.frame(
    Item   = item_names,
    Label  = label_col,
    Lambda = round(fit$lambda, 3),
    Psi    = round(fit$psi,    3),
    stringsAsFactors = FALSE
  )

  if (!is.null(boot_res)) {
    df$Lambda_SE  <- round(boot_res$se_lambda, 3)
    df$Lambda_CI_L <- if (!is.null(boot_res$ci_lambda)) {
      round(boot_res$ci_lambda[1, ], 3)
    } else round(fit$lambda - 1.96 * boot_res$se_lambda, 3)
    df$Lambda_CI_U <- if (!is.null(boot_res$ci_lambda)) {
      round(boot_res$ci_lambda[2, ], 3)
    } else round(fit$lambda + 1.96 * boot_res$se_lambda, 3)
    df$Psi_SE <- round(boot_res$se_psi, 3)
  }

  attr(df, "pi_L")    <- fit$pi_L
  attr(df, "pi_L_SE") <- if (!is.null(boot_res)) boot_res$se_pi_L else NA
  attr(df, "pi_L_CI") <- if (!is.null(boot_res)) boot_res$ci_pi_L else c(NA, NA)
  df
}


#' Format a Model Comparison Table
#'
#' Rounds numeric columns of a data frame returned by [fnmm_select()] for
#' direct insertion into manuscripts.
#'
#' @param select_tab Data frame returned by [fnmm_select()], or an object
#'   returned by [fnmm_compare()].
#' @param digits Integer. Number of decimal places. Default `2`.
#'
#' @return The input data frame with rounded numeric columns.
#'
#' @seealso [fnmm_select()]
#'
#' @examples
#' data(fnmm_sim)
#' sel <- fnmm_select(fnmm_sim, rho_grid = c(0.20, 0.10), K_max = 2,
#'                    n_starts = 1, seed = 1)
#' fnmm_table_model(sel)
#' @export
fnmm_table_model <- function(select_tab, digits = 2) {
  if (inherits(select_tab, "fnmm_comparison")) select_tab <- select_tab$table
  out      <- select_tab
  num_cols <- c("loglik", "AIC", "BIC", "ICL_BIC", "dBIC",
                grep("^delta_", names(out), value = TRUE))
  for (col in num_cols[num_cols %in% names(out)]) {
    out[[col]] <- round(out[[col]], digits)
  }
  out
}


#' Build a Network Edge List Table
#'
#' Produces a data frame of non-zero partial correlations from the FNMM
#' network component, sorted by absolute partial correlation descending.
#'
#' @param fit An object of class `"fnmm"` returned by [fnmm_fit()].
#' @param labels Optional named character vector of human-readable item
#'   labels.
#' @param threshold Numeric. Minimum absolute partial correlation to
#'   include in the table. Default `0` (all non-zero edges).
#'
#' @return A data frame with columns `Item_i`, `Item_j`, `Pcor`, `Omega`,
#'   sorted by `|Pcor|` descending. An empty data frame is returned when
#'   no edges exceed the threshold.
#'
#' @seealso [fnmm_table_params()], [plot_fnmm_network()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' fnmm_table_network(fit)
#' @export
fnmm_table_network <- function(fit, labels = NULL, threshold = 0) {
  stopifnot(inherits(fit, "fnmm"))
  pcor <- fit$pcor
  ut   <- which(upper.tri(pcor) & abs(pcor) > threshold, arr.ind = TRUE)

  if (nrow(ut) == 0) {
    return(data.frame(Item_i = character(0), Item_j = character(0),
                      Pcor   = numeric(0),   Omega  = numeric(0)))
  }

  item_names <- fit$colnames
  labs <- if (!is.null(labels)) {
    if (is.null(names(labels))) labels else labels[item_names]
  } else item_names

  df <- data.frame(
    Item_i = labs[ut[, 1]],
    Item_j = labs[ut[, 2]],
    Pcor   = round(pcor[ut],       4),
    Omega  = round(fit$Omega[ut],  4),
    stringsAsFactors = FALSE
  )
  df[order(abs(df$Pcor), decreasing = TRUE), ]
}


#' Summarize Component Membership
#'
#' Returns a data frame summarizing the number of respondents, proportions,
#' confident classifications, and mean posterior entropy for each component.
#'
#' @param fit An object of class `"fnmm"` returned by [fnmm_fit()].
#'
#' @return A data frame with one row per component (`"LV"`, `"Network"`)
#'   and columns `Component`, `n`, `Proportion`, `n_confident_high`,
#'   `n_ambiguous`, `Mean_entropy`.
#'
#' @seealso [fnmm_classify()], [fnmm_entropy()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' fnmm_table_classification(fit)
#' @export
fnmm_table_classification <- function(fit) {
  stopifnot(inherits(fit, "fnmm"))
  cls <- fnmm_classify(fit)
  ent <- fnmm_entropy(fit)
  data.frame(
    Component        = c("LV", "Network"),
    n                = c(sum(cls$class == "LV"), sum(cls$class == "Network")),
    Proportion       = round(c(fit$pi_L, 1 - fit$pi_L), 4),
    n_confident_high = c(ent$n_confident_LV, ent$n_confident_Net),
    n_ambiguous      = c(NA_integer_, ent$n_ambiguous),
    Mean_entropy     = round(c(mean(ent$H_i[cls$class == "LV"]),
                                mean(ent$H_i[cls$class == "Network"])), 4)
  )
}
