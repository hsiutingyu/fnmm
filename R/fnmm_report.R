# ============================================================
# File:   fnmm_report.R
# Author: H.-T. Yu
# Desc:   Plain-language interpretation of an FNMM fit.
# ============================================================

#' Plain-Language Interpretation of an FNMM Fit
#'
#' Translates the numerical output of an FNMM fit into a structured,
#' plain-language narrative aimed at applied researchers without an extensive
#' statistical background. The report summarizes which structure (latent factor
#' versus network) predominates in the sample, the quality of the respondent
#' classification, the strongest factor loadings and network edges, and a set
#' of context-sensitive cautions and recommended next steps.
#'
#' @param fit An object of class `"fnmm"` returned by [fnmm_fit()] or [fnmm()].
#' @param boot_res Optional output of [fnmm_boot_se()]. When supplied, the
#'   uncertainty around `pi_L` is included in the narrative.
#' @param labels Optional named character vector of human-readable item labels
#'   (names matching `fit$colnames`).
#' @param top_edges Integer. Number of strongest network edges to describe.
#'   Default `5`.
#'
#' @return An object of class `"fnmm_report"`: a list with a `lines` element
#'   (the character vector of the narrative) and a `summary` element (a named
#'   list of the key quantities). The `print` method renders the narrative.
#'
#' @seealso [fnmm()], [summary.fnmm()], [fnmm_classify()], [fnmm_entropy()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' fnmm_report(fit)
#' @export
fnmm_report <- function(fit, boot_res = NULL, labels = NULL, top_edges = 5) {
  stopifnot(inherits(fit, "fnmm"))

  item_names <- fit$colnames
  labs <- if (!is.null(labels)) {
    if (is.null(names(labels))) stats::setNames(labels, item_names)
    else labels[item_names]
  } else stats::setNames(item_names, item_names)

  cls <- fnmm_classify(fit)
  ent <- fnmm_entropy(fit)
  n_lv  <- sum(cls$class == "LV")
  n_net <- sum(cls$class == "Network")
  pi_L  <- fit$pi_L
  pi_N  <- 1 - pi_L

  # Which component predominates
  dominant <- if (pi_L >= 0.65) "latent-variable (factor)" else
              if (pi_L <= 0.35) "network"                  else "mixed"
  bal_txt <- switch(
    dominant,
    "latent-variable (factor)" = paste0(
      "The factor (latent-variable) structure predominates: a common ",
      "underlying dimension accounts for the responses of an estimated ",
      sprintf("%.0f%%", 100 * pi_L), " of respondents."),
    "network" = paste0(
      "The network structure predominates: direct item-to-item associations ",
      "(partial correlations) describe an estimated ",
      sprintf("%.0f%%", 100 * pi_N), " of respondents."),
    paste0("Neither structure clearly predominates: roughly ",
           sprintf("%.0f%%", 100 * pi_L), " of respondents follow a factor ",
           "structure and ", sprintf("%.0f%%", 100 * pi_N),
           " follow a network structure. This balanced split is itself the ",
           "substantive finding: the sample is structurally heterogeneous.")
  )

  pi_unc <- if (!is.null(boot_res)) sprintf(
    " (bootstrap SE = %.3f; 95%% CI [%.3f, %.3f])",
    boot_res$se_pi_L, boot_res$ci_pi_L[1], boot_res$ci_pi_L[2]) else ""

  # Classification quality from relative entropy
  relH <- ent$relative_H
  qual <- if (relH < 0.20) "excellent" else
          if (relH < 0.35) "good"      else
          if (relH < 0.55) "fair"      else "weak"
  qual_txt <- paste0(
    "Classification quality is ", qual, " (relative entropy = ",
    sprintf("%.2f", relH), ", where 0 is perfect separation and 1 is no ",
    "separation). ", ent$n_ambiguous, " of ", fit$N,
    " respondents are ambiguous (posterior probability between 0.15 and 0.85).")

  # Factor loadings narrative
  lam <- fit$lambda
  ord <- order(abs(lam), decreasing = TRUE)
  strong <- which(abs(lam) >= 0.50)
  weak   <- which(abs(lam) <  0.30)
  load_txt <- paste0(
    "Within the factor component, loadings range from ",
    sprintf("%.2f", min(lam)), " to ", sprintf("%.2f", max(lam)),
    " (mean ", sprintf("%.2f", mean(lam)), "). ",
    if (length(strong) > 0) paste0(
      "Strong indicators (|loading| >= 0.50): ",
      paste(labs[strong], collapse = ", "), ". ") else "",
    if (length(weak) > 0) paste0(
      "Weak indicators (|loading| < 0.30) that the common factor explains ",
      "poorly: ", paste(labs[weak], collapse = ", "), ".") else
      "All indicators load at least moderately on the common factor.")

  # Network edges narrative
  pcor <- fit$pcor
  ut <- which(upper.tri(pcor) & pcor != 0, arr.ind = TRUE)
  n_edges <- nrow(ut)
  if (n_edges > 0) {
    ev   <- pcor[ut]
    o    <- order(abs(ev), decreasing = TRUE)
    k    <- min(top_edges, n_edges)
    pair_txt <- vapply(o[seq_len(k)], function(idx) {
      sprintf("%s--%s (%.2f)", labs[ut[idx, 1]], labs[ut[idx, 2]], ev[idx])
    }, character(1))
    edge_txt <- paste0(
      "The network component contains ", n_edges,
      " non-zero partial correlation(s) out of ", choose(fit$J, 2),
      " possible (density = ", sprintf("%.2f", n_edges / choose(fit$J, 2)),
      "). Strongest connections: ", paste(pair_txt, collapse = "; "), ".")
  } else {
    edge_txt <- paste0(
      "The network component contains no non-zero partial correlations at the ",
      "current penalty (rho = ", sprintf("%.3f", fit$rho),
      "); consider a smaller rho if a denser network is expected.")
  }

  # Cautions
  cautions <- character(0)
  if (pi_L < 0.05 || pi_L > 0.95) cautions <- c(cautions, paste0(
    "The mixing proportion is near a boundary (pi_L = ", sprintf("%.3f", pi_L),
    "), which can indicate a degenerate solution. Re-fit with more random ",
    "restarts (n_starts) and inspect rho."))
  if (abs(pi_L - 0.5) < 0.05) cautions <- c(cautions, paste0(
    "pi_L is close to 0.5, where the two components can swap labels. ",
    "Interpret component-specific parameters and bootstrap SEs cautiously."))
  if (!fit$converged) cautions <- c(cautions,
    "The EM algorithm did not meet the convergence tolerance; increase ",
    "max_iter or n_starts.")
  if (relH >= 0.55) cautions <- c(cautions, paste0(
    "High posterior entropy suggests the two structures are difficult to ",
    "distinguish in this sample; treat the split as tentative."))
  if (length(cautions) == 0)
    cautions <- "No major diagnostic concerns were flagged for this fit."

  # Assemble narrative
  hr <- paste(rep("-", 64), collapse = "")
  lines <- c(
    hr,
    "FNMM Result Interpretation",
    hr,
    sprintf("Data: %d respondents, %d indicators. Penalty rho = %.3f.",
            fit$N, fit$J, fit$rho),
    sprintf("Fit: log-likelihood = %.1f, BIC = %.1f, ICL-BIC = %.1f.",
            fit$loglik, fit$BIC, fit$ICL_BIC),
    "",
    "1. What structure did the model find?",
    .wrap(paste0(bal_txt, " Estimated factor proportion pi_L = ",
                 sprintf("%.3f", pi_L), pi_unc, ".")),
    "",
    "2. How were respondents classified?",
    .wrap(sprintf(paste0("By the maximum-posterior rule, %d respondents ",
                         "(%.0f%%) are assigned to the factor component and ",
                         "%d (%.0f%%) to the network component."),
                  n_lv, 100 * n_lv / fit$N, n_net, 100 * n_net / fit$N)),
    .wrap(qual_txt),
    "",
    "3. The factor (latent-variable) component",
    .wrap(load_txt),
    "",
    "4. The network component",
    .wrap(edge_txt),
    "",
    "5. Cautions and diagnostics",
    unlist(lapply(cautions, function(ct) .wrap(paste0("- ", ct), indent = 3))),
    "",
    "6. Recommended next steps",
    "   - Inspect plot_fnmm_structure(fit) and plot_fnmm_dashboard(fit).",
    "   - Run a rho sensitivity check (see fnmm_rho_select / plot_fnmm_rho_sensitivity).",
    "   - Compare against pure CFA and GGM with fnmm_select(data).",
    if (is.null(boot_res))
      "   - Add bootstrap SEs: fnmm_boot_se(fit, data) for inferential uncertainty."
    else
      "   - Report pi_L with its bootstrap CI and the loading table from fnmm_table_params().",
    hr
  )

  structure(
    list(
      lines   = lines,
      summary = list(N = fit$N, J = fit$J, rho = fit$rho,
                     pi_L = pi_L, pi_N = pi_N, dominant = dominant,
                     n_lv = n_lv, n_net = n_net,
                     relative_entropy = relH, classification_quality = qual,
                     n_edges = n_edges, converged = fit$converged)
    ),
    class = "fnmm_report"
  )
}

#' @export
print.fnmm_report <- function(x, ...) {
  cat(paste(x$lines, collapse = "\n"), "\n")
  invisible(x)
}

# Internal: wrap a long string to ~64 chars with optional left indent.
.wrap <- function(txt, width = 64, indent = 3) {
  pad <- paste(rep(" ", indent), collapse = "")
  wrapped <- strwrap(txt, width = width)
  paste(paste0(pad, wrapped), collapse = "\n")
}
