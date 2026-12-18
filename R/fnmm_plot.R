# ============================================================
# File:   fnmm_plot.R
# Author: H.-T. Yu
# Desc:   Visualization functions for FNMM results.
#         All functions return ggplot2 objects invisibly.
# ============================================================

#' Plot the GGM Network Component
#'
#' Renders the network component of an FNMM fit (or a standalone
#' `"fnmm_ggm"` object) as a network graph using \pkg{qgraph}.
#' Positive partial correlations are drawn in blue; negative in red.
#' Edge width is proportional to absolute partial correlation magnitude.
#'
#' @param fit An object of class `"fnmm"` or `"fnmm_ggm"`.
#' @param labels Optional character vector of human-readable node labels.
#' @param layout \pkg{qgraph} layout algorithm. Default `"spring"`.
#' @param ... Additional arguments passed to [qgraph::qgraph()].
#'
#' @return The partial correlation matrix, invisibly.
#'
#' @seealso [fit_ggm()], [plot_fnmm_heatmap()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' if (requireNamespace("qgraph", quietly = TRUE)) {
#'   plot_fnmm_network(fit)
#' }
#' @export
plot_fnmm_network <- function(fit, labels = NULL, layout = "spring", ...) {
  if (!requireNamespace("qgraph", quietly = TRUE)) {
    warning("Package 'qgraph' is required for plot_fnmm_network(). ",
            "Please install it from CRAN.")
    return(invisible(NULL))
  }

  if (inherits(fit, "fnmm")) {
    pcor       <- fit$pcor
    item_names <- fit$colnames
    title_str  <- "FNMM: Network Component (Partial Correlations)"
  } else if (inherits(fit, "fnmm_ggm")) {
    pcor       <- fit$pcor
    item_names <- fit$item_names
    title_str  <- "GGM: Partial Correlations"
  } else {
    stop("fit must be of class 'fnmm' or 'fnmm_ggm'.")
  }

  node_labels <- if (!is.null(labels)) {
    if (is.null(names(labels))) labels else labels[item_names]
  } else item_names

  qgraph::qgraph(
    pcor,
    layout      = layout,
    title       = title_str,
    labels      = node_labels,
    posCol      = "#2166AC",
    negCol      = "#D6604D",
    edge.width  = 1.5,
    node.width  = 1.2,
    border.color = "gray30",
    ...
  )
  invisible(pcor)
}


#' Plot Factor Loadings with Optional Bootstrap Confidence Intervals
#'
#' Displays factor loadings from the LV component as a horizontal bar chart,
#' with optional 95% bootstrap error bars.
#'
#' @param fit An object of class `"fnmm"` or `"fnmm_cfa"`.
#' @param boot_res Optional. Output of [fnmm_boot_se()].
#' @param labels Optional character vector of human-readable item labels.
#' @param color Fill color for bars. Default `"#2166AC"`.
#'
#' @return A `ggplot` object, invisibly.
#'
#' @seealso [fnmm_boot_se()], [plot_fnmm_summary()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' plot_fnmm_loadings(fit)
#' @export
plot_fnmm_loadings <- function(fit, boot_res = NULL, labels = NULL,
                                color = "#2166AC") {
  if (inherits(fit, "fnmm")) {
    lambda     <- fit$lambda
    item_names <- fit$colnames
  } else if (inherits(fit, "fnmm_cfa")) {
    lambda     <- fit$lambda
    item_names <- fit$item_names
  } else stop("fit must be of class 'fnmm' or 'fnmm_cfa'.")

  node_labels <- if (!is.null(labels)) {
    if (is.null(names(labels))) labels else labels[item_names]
  } else item_names

  df <- data.frame(
    item   = factor(node_labels, levels = rev(node_labels)),
    lambda = lambda,
    se     = if (!is.null(boot_res)) boot_res$se_lambda
             else rep(NA_real_, length(lambda))
  )

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$lambda, y = .data$item)) +
    ggplot2::geom_col(fill = color, alpha = 0.82, width = 0.60)

  if (!is.null(boot_res)) {
    p <- p + ggplot2::geom_errorbarh(
      ggplot2::aes(xmin = .data$lambda - 1.96 * .data$se,
                   xmax = .data$lambda + 1.96 * .data$se),
      height = 0.25, linewidth = 0.7, color = "gray30"
    )
  }

  lim_max <- max(df$lambda +
                   if (!is.null(boot_res)) 1.96 * df$se else 0,
                 na.rm = TRUE) * 1.25

  p <- p +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                        color = "gray40") +
    ggplot2::geom_text(
      ggplot2::aes(label = sprintf("%.3f", .data$lambda)),
      hjust = -0.15, size = 3.2, color = "gray20"
    ) +
    ggplot2::xlim(min(0, min(df$lambda, na.rm = TRUE) - 0.05), lim_max) +
    ggplot2::labs(
      title = "LV Component: Factor Loadings",
      x = if (!is.null(boot_res)) "Factor Loading (+-1.96 SE)" else
            "Factor Loading",
      y = NULL
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
  print(p)
  invisible(p)
}


#' Plot Posterior Component Membership Histogram
#'
#' Displays a histogram of posterior LV-component probabilities (gamma_L),
#' colored by hard component assignment.
#'
#' @param fit An object of class `"fnmm"` returned by [fnmm_fit()].
#' @param bins Integer. Number of histogram bins. Default `50`.
#'
#' @return A `ggplot` object, invisibly.
#'
#' @seealso [fnmm_classify()], [plot_fnmm_summary()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' plot_fnmm_membership(fit)
#' @export
plot_fnmm_membership <- function(fit, bins = 50) {
  stopifnot(inherits(fit, "fnmm"))
  cls   <- fnmm_classify(fit)
  n_lv  <- sum(cls$class == "LV")
  n_net <- sum(cls$class == "Network")

  p <- ggplot2::ggplot(cls, ggplot2::aes(x = .data$gamma_L,
                                          fill = .data$class)) +
    ggplot2::geom_histogram(bins = bins, alpha = 0.78, color = "white") +
    ggplot2::scale_fill_manual(
      values = c("LV" = "#2166AC", "Network" = "#D6604D"),
      name   = "Assigned Component"
    ) +
    ggplot2::geom_vline(xintercept = 0.5, linetype = "dashed",
                        color = "gray30", linewidth = 0.7) +
    ggplot2::labs(
      title    = "Posterior Membership Probabilities",
      subtitle = sprintf(
        "LV: n = %d (%.1f%%)     Network: n = %d (%.1f%%)     pi_L = %.3f",
        n_lv, 100 * n_lv / fit$N, n_net, 100 * n_net / fit$N, fit$pi_L
      ),
      x = "gamma_iL (Posterior Probability of LV Component)",
      y = "Count"
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(legend.position = "top",
                   panel.grid.minor = ggplot2::element_blank())
  print(p)
  invisible(p)
}


#' Plot the ECM Convergence Trace
#'
#' Displays the penalized log-likelihood (the objective that the ECM
#' algorithm maximizes, which is non-decreasing over iterations) across the
#' iterations of the best start. The unpenalized log-likelihood, which need
#' not increase monotonically when `rho > 0`, is shown as a dashed line.
#' For fits without a stored objective trace the log-likelihood alone is
#' shown.
#'
#' @param fit An object of class `"fnmm"` returned by [fnmm_fit()].
#'
#' @return A `ggplot` object, invisibly.
#'
#' @seealso [fnmm_fit()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' plot_fnmm_convergence(fit)
#' @export
plot_fnmm_convergence <- function(fit) {
  stopifnot(inherits(fit, "fnmm"))
  tr <- .conv_trace(fit)
  conv_df <- data.frame(iteration = seq_along(tr$y), value = tr$y)
  p <- ggplot2::ggplot(conv_df, ggplot2::aes(x = .data$iteration,
                                               y = .data$value)) +
    ggplot2::geom_line(color = "#1b7837", linewidth = 0.9) +
    ggplot2::geom_point(size = 0.9, color = "#1b7837", alpha = 0.55)
  if (!is.null(tr$ll) && isTRUE(fit$rho > 0)) {
    p <- p + ggplot2::geom_line(
      data = data.frame(iteration = seq_along(tr$ll), value = tr$ll),
      linetype = "dashed", color = "gray45", linewidth = 0.6)
  }
  p <- p +
    ggplot2::labs(
      title    = "ECM Convergence Trace",
      subtitle = sprintf(
        "Best start (%d) | Iter = %d | Converged: %s%s",
        fit$start_idx, fit$n_iter, ifelse(fit$converged, "YES", "NO"),
        if (!is.null(fit$min_delta_obj) && is.finite(fit$min_delta_obj))
          sprintf(" | min one-step change %.1e", fit$min_delta_obj) else ""),
      x = "Iteration",
      y = tr$label,
      caption = if (!is.null(tr$ll) && isTRUE(fit$rho > 0))
        "Solid: penalized log-likelihood (objective); dashed: log-likelihood" else NULL
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
  print(p)
  invisible(p)
}

# Trace to display: the penalized objective when stored (v >= 1.1.0),
# otherwise the log-likelihood.
.conv_trace <- function(fit) {
  if (!is.null(fit$obj_trace) && length(fit$obj_trace)) {
    list(y = fit$obj_trace, ll = fit$ll_trace,
         label = if (isTRUE(fit$rho > 0)) "Penalized log-likelihood" else "Log-likelihood")
  } else {
    list(y = fit$ll_trace, ll = NULL, label = "Log-likelihood")
  }
}


#' Plot Model Comparison (Lollipop Chart)
#'
#' Displays information criteria for candidate models from [fnmm_select()]
#' as a horizontal lollipop chart. The best model (minimum criterion) is
#' highlighted in red.
#'
#' @param select_tab Data frame returned by [fnmm_select()], or an object
#'   returned by [fnmm_compare()].
#' @param criterion Character. Column to plot: `"BIC"`, `"AIC"`, or
#'   `"ICL_BIC"`. Default `"BIC"`.
#'
#' @return A `ggplot` object, invisibly.
#'
#' @seealso [fnmm_select()], [fnmm_compare()], [fnmm_table_model()]
#'
#' @examples
#' data(fnmm_sim)
#' sel <- fnmm_select(fnmm_sim, rho_grid = c(0.20, 0.10), K_max = 2,
#'                    n_starts = 1, seed = 1)
#' plot_fnmm_model_comparison(sel)
#' @export
plot_fnmm_model_comparison <- function(select_tab, criterion = "BIC") {
  if (inherits(select_tab, "fnmm_comparison")) select_tab <- select_tab$table
  df       <- select_tab
  df$model <- factor(df$model, levels = rev(df$model))
  val_col  <- df[[criterion]]

  p <- ggplot2::ggplot(df, ggplot2::aes(x = val_col, y = .data$model)) +
    ggplot2::geom_segment(
      ggplot2::aes(x    = min(val_col, na.rm = TRUE),
                   xend = val_col,
                   y    = .data$model,
                   yend = .data$model),
      color = "gray70", linewidth = 0.7
    ) +
    ggplot2::geom_point(
      ggplot2::aes(color = val_col == min(val_col, na.rm = TRUE)),
      size = 4
    ) +
    ggplot2::scale_color_manual(
      values = c("TRUE" = "#D6604D", "FALSE" = "#2166AC"),
      labels = c("TRUE" = "Best model", "FALSE" = "Other"),
      name   = NULL
    ) +
    ggplot2::labs(
      title = paste0("Model Comparison (", criterion, ")"),
      x     = criterion,
      y     = "Model"
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(legend.position = "top",
                   panel.grid.minor = ggplot2::element_blank())
  print(p)
  invisible(p)
}


#' Plot Regularization Sensitivity: pi_L and Edge Count Across rho
#'
#' Displays how the estimated LV proportion (pi_L) and the number of
#' network edges vary across the rho grid from [fnmm_rho_select()].
#' The BIC-selected rho is indicated with a dashed vertical line.
#'
#' @param rho_tab Data frame `$rho_table` from [fnmm_rho_path()] or
#'   [fnmm_rho_select()], or the path object itself.
#'
#' @return A `patchwork` composite `ggplot` object, invisibly.
#'
#' @seealso [fnmm_rho_select()]
#'
#' @examples
#' data(fnmm_sim)
#' path <- fnmm_rho_path(fnmm_sim, rho_grid = c(0.20, 0.10, 0.05, 0.02),
#'                       n_starts_first = 1, n_fresh = 0, seed = 1)
#' plot_fnmm_rho_sensitivity(path$rho_table)
#' @export
plot_fnmm_rho_sensitivity <- function(rho_tab) {
  if (inherits(rho_tab, "fnmm_path")) rho_tab <- rho_tab$rho_table
  df       <- rho_tab[!is.na(rho_tab$BIC), ]
  best_rho <- df$rho[which.min(df$BIC)]

  p1 <- ggplot2::ggplot(df, ggplot2::aes(x = .data$rho, y = .data$pi_L)) +
    ggplot2::geom_line(color = "#2166AC", linewidth = 1) +
    ggplot2::geom_point(size = 2.5, color = "#2166AC") +
    ggplot2::geom_vline(xintercept = best_rho,
                        linetype = "dashed", color = "#D6604D") +
    ggplot2::annotate("text", x = best_rho,
                      y = max(df$pi_L, na.rm = TRUE),
                      label = paste0("BIC-opt\nrho=", best_rho),
                      hjust = -0.1, size = 3.2, color = "#D6604D") +
    ggplot2::labs(title = "pi_L Stability Across rho",
                  x = "Regularization (rho)",
                  y = "Estimated pi_L") +
    ggplot2::theme_bw(base_size = 12)

  p2 <- ggplot2::ggplot(df, ggplot2::aes(x = .data$rho,
                                          y = .data$n_edges)) +
    ggplot2::geom_line(color = "#762a83", linewidth = 1) +
    ggplot2::geom_point(size = 2.5, color = "#762a83") +
    ggplot2::geom_vline(xintercept = best_rho,
                        linetype = "dashed", color = "#D6604D") +
    ggplot2::labs(title = "Network Sparsity Across rho",
                  x = "Regularization (rho)",
                  y = "Non-zero Edges") +
    ggplot2::theme_bw(base_size = 12)

  p <- patchwork::wrap_plots(p1, p2, ncol = 2)
  print(p)
  invisible(p)
}


#' Plot the Partial Correlation Heatmap of the GGM Component
#'
#' Displays the partial correlation matrix of the network component as a
#' symmetric color-coded heatmap (positive = blue, negative = red, zero
#' entries left blank).
#'
#' @param fit An object of class `"fnmm"` or `"fnmm_ggm"`.
#' @param labels Optional named character vector of human-readable item
#'   labels.
#'
#' @return A `ggplot` object, invisibly.
#'
#' @seealso [plot_fnmm_network()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' plot_fnmm_heatmap(fit)
#' @export
plot_fnmm_heatmap <- function(fit, labels = NULL) {
  if (inherits(fit, "fnmm")) {
    pcor <- fit$pcor; item_names <- fit$colnames
  } else if (inherits(fit, "fnmm_ggm")) {
    pcor <- fit$pcor; item_names <- fit$item_names
  } else stop("fit must be 'fnmm' or 'fnmm_ggm'.")

  node_labels <- if (!is.null(labels)) {
    if (is.null(names(labels))) labels else labels[item_names]
  } else item_names

  diag(pcor) <- NA
  df_long <- as.data.frame(as.table(pcor))
  df_long$Var1 <- factor(node_labels[as.numeric(df_long$Var1)],
                          levels = node_labels)
  df_long$Var2 <- factor(node_labels[as.numeric(df_long$Var2)],
                          levels = rev(node_labels))
  df_long <- df_long[!is.na(df_long$Freq), ]

  p <- ggplot2::ggplot(df_long, ggplot2::aes(x = .data$Var1,
                                               y = .data$Var2,
                                               fill = .data$Freq)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.5) +
    ggplot2::scale_fill_gradient2(
      low = "#D6604D", mid = "white", high = "#2166AC",
      midpoint = 0, limits = c(-1, 1),
      name = "Partial\nCorrelation"
    ) +
    ggplot2::geom_text(
      ggplot2::aes(label = ifelse(!is.na(.data$Freq) & .data$Freq != 0,
                                   sprintf("%.2f", .data$Freq), "")),
      size = 2.8, color = "gray20"
    ) +
    ggplot2::labs(
      title = "Network Component: Partial Correlation Heatmap",
      x = NULL, y = NULL
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      axis.text.x     = ggplot2::element_text(angle = 45, hjust = 1),
      panel.grid      = ggplot2::element_blank(),
      legend.position = "right"
    )
  print(p)
  invisible(p)
}


#' 4-Panel Diagnostic Summary Plot
#'
#' Assembles a 2 x 2 patchwork of: (A) factor loadings, (B) posterior
#' membership histogram, (C) EM convergence trace, and (D) per-component
#' posterior entropy violin. This is the default output of [plot.fnmm()].
#'
#' @param fit An object of class `"fnmm"` returned by [fnmm_fit()].
#' @param boot_res Optional. Output of [fnmm_boot_se()]. When provided,
#'   bootstrap error bars are added to panel A.
#' @param labels Optional character vector of human-readable item labels.
#'
#' @return A `patchwork` composite `ggplot` object, invisibly.
#'
#' @seealso [plot_fnmm_structure()], [plot_fnmm_publication()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' plot_fnmm_summary(fit)
#' @export
plot_fnmm_summary <- function(fit, boot_res = NULL, labels = NULL) {
  stopifnot(inherits(fit, "fnmm"))

  cls         <- fnmm_classify(fit)
  ent         <- fnmm_entropy(fit)
  item_names  <- fit$colnames
  node_labels <- if (!is.null(labels)) {
    if (is.null(names(labels))) labels else labels[item_names]
  } else item_names

  # Panel A: Factor loadings
  df_load <- data.frame(
    item   = factor(node_labels, levels = rev(node_labels)),
    lambda = fit$lambda,
    se     = if (!is.null(boot_res)) boot_res$se_lambda else rep(0, fit$J)
  )
  p_load <- ggplot2::ggplot(df_load, ggplot2::aes(x = .data$lambda,
                                                    y = .data$item)) +
    ggplot2::geom_col(fill = "#2166AC", alpha = 0.80, width = 0.6) +
    {if (!is.null(boot_res))
      ggplot2::geom_errorbarh(
        ggplot2::aes(xmin = .data$lambda - 1.96 * .data$se,
                     xmax = .data$lambda + 1.96 * .data$se),
        height = 0.25, linewidth = 0.6, color = "gray30")} +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                        color = "gray40") +
    ggplot2::labs(title = "A. Factor Loadings (LV Component)",
                  x = "Loading", y = NULL) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())

  # Panel B: Posterior membership histogram
  p_memb <- ggplot2::ggplot(cls, ggplot2::aes(x = .data$gamma_L,
                                                fill = .data$class)) +
    ggplot2::geom_histogram(bins = 40, alpha = 0.78, color = "white") +
    ggplot2::scale_fill_manual(
      values = c("LV" = "#2166AC", "Network" = "#D6604D"), name = NULL
    ) +
    ggplot2::geom_vline(xintercept = 0.5, linetype = "dashed",
                        color = "gray30", linewidth = 0.6) +
    ggplot2::labs(
      title = sprintf("B. Membership: pi_L = %.3f", fit$pi_L),
      x     = "gamma_iL",
      y     = "Count"
    ) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(legend.position = "top",
                   panel.grid.minor = ggplot2::element_blank())

  # Panel C: Convergence trace
  tr      <- .conv_trace(fit)
  conv_df <- data.frame(iter = seq_along(tr$y), ll = tr$y)
  p_conv  <- ggplot2::ggplot(conv_df, ggplot2::aes(x = .data$iter,
                                                     y = .data$ll)) +
    ggplot2::geom_line(color = "#1b7837", linewidth = 0.9) +
    ggplot2::labs(title = sprintf("C. ECM Convergence (%d iter)", fit$n_iter),
                  x = "Iteration", y = tr$label) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())

  # Panel D: Posterior entropy by component
  cls$H_i <- ent$H_i
  p_ent <- ggplot2::ggplot(cls, ggplot2::aes(x = .data$class,
                                               y = .data$H_i,
                                               fill = .data$class)) +
    ggplot2::geom_violin(alpha = 0.55, trim = FALSE) +
    ggplot2::geom_boxplot(width = 0.15, fill = "white",
                           outlier.size = 0.6) +
    ggplot2::scale_fill_manual(
      values = c("LV" = "#2166AC", "Network" = "#D6604D"),
      guide  = "none"
    ) +
    ggplot2::labs(
      title = sprintf("D. Entropy (H-bar = %.3f)", ent$H_bar),
      x = NULL, y = "Posterior Entropy H_i"
    ) +
    ggplot2::theme_bw(base_size = 10)

  p_combined <- patchwork::wrap_plots(p_load, p_memb, p_conv, p_ent,
                                       ncol = 2) +
    patchwork::plot_annotation(
      title    = "FNMM Diagnostic Summary",
      subtitle = sprintf(
        "N = %d | J = %d | rho = %.3f | LogLik = %.2f | BIC = %.2f",
        fit$N, fit$J, fit$rho, fit$loglik, fit$BIC
      ),
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(size = 14, face = "bold")
      )
    )
  print(p_combined)
  invisible(p_combined)
}


#' Signature Dual-Panel FNMM Structure Plot
#'
#' The primary FNMM structure visualization. Renders a three-panel figure:
#' (left) CFA path diagram with factor-to-indicator edges scaled by loading
#' magnitude, (center) mixture proportion strip showing pi_L and pi_N
#' percentages, and (right) GGM network in circular layout with partial
#' correlations as edge weights.
#'
#' @param fit An object of class `"fnmm"` returned by [fnmm_fit()].
#' @param labels Optional named character vector of human-readable item
#'   labels. When any label exceeds four characters, item codes are placed
#'   inside nodes and full labels are placed outside the circle.
#' @param palette Named list with `"lv"` and `"net"` color codes.
#'   Defaults to blue/red: `list(lv = "#2166AC", net = "#D6604D")`.
#' @param show_edge_labels Logical. Print partial correlation values on GGM
#'   edges. Default `FALSE`.
#' @param save_path Character or `NULL`. If provided, the figure is saved
#'   to this path via [ggplot2::ggsave()].
#' @param width,height Figure dimensions in inches for saving. Defaults
#'   12 x 7.
#'
#' @return A `patchwork` composite `ggplot` object, invisibly.
#'
#' @seealso [plot_fnmm_publication()], [plot_fnmm_summary()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' plot_fnmm_structure(fit)
#' @export
plot_fnmm_structure <- function(fit, labels = NULL,
                                 palette = list(lv = "#2166AC",
                                                net = "#D6604D"),
                                 show_edge_labels = FALSE,
                                 save_path = NULL,
                                 width = 12, height = 7) {
  stopifnot(inherits(fit, "fnmm"))

  J           <- fit$J
  item_names  <- fit$colnames
  node_labels <- if (!is.null(labels)) {
    if (is.null(names(labels))) labels else labels[item_names]
  } else item_names

  use_external <- any(nchar(node_labels) > 4)
  short_codes  <- item_names
  lambda <- fit$lambda
  pcor   <- fit$pcor

  # ---- CFA panel geometry ----
  item_y   <- seq_len(J)
  factor_x <- 0.10; item_x <- 0.48; label_x <- 0.50

  df_nodes_cfa <- data.frame(
    x     = c(factor_x, rep(item_x, J)),
    y     = c(mean(item_y), item_y),
    label = c("F", node_labels),
    type  = c("factor", rep("item", J))
  )
  df_edges_cfa <- data.frame(
    x = factor_x, xend = item_x - 0.02,
    y = mean(item_y), yend = item_y,
    w = abs(lambda), lam = lambda
  )

  p_cfa <- ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = df_edges_cfa,
      ggplot2::aes(x = .data$x, xend = .data$xend,
                   y = .data$y, yend = .data$yend,
                   linewidth = .data$w, color = .data$lam),
      arrow = ggplot2::arrow(length = ggplot2::unit(0.12, "inches"),
                             type = "closed"),
      alpha = 0.80
    ) +
    ggplot2::scale_color_gradient2(
      low = "#D6604D", mid = "gray70", high = palette$lv,
      midpoint = 0, limits = c(-1, 1),
      name = "lambda", guide = "colorbar"
    ) +
    ggplot2::scale_linewidth(range = c(0.3, 2.5), guide = "none") +
    ggplot2::geom_point(
      data = df_nodes_cfa,
      ggplot2::aes(x = .data$x, y = .data$y,
                   size = ifelse(.data$type == "factor", 8, 4),
                   fill = ifelse(.data$type == "factor",
                                 palette$lv, "gray85")),
      shape = 21, color = "gray30", stroke = 0.5
    ) +
    ggplot2::scale_size_identity() +
    ggplot2::scale_fill_identity() +
    ggplot2::geom_text(
      data = df_nodes_cfa[df_nodes_cfa$type == "factor", ],
      ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
      color = "white", fontface = "bold", size = 4.5
    ) +
    ggplot2::geom_text(
      data = df_nodes_cfa[df_nodes_cfa$type == "item", ],
      ggplot2::aes(x = label_x + 0.02, y = .data$y, label = .data$label),
      hjust = 0, size = 3.2, color = "gray20"
    ) +
    ggplot2::geom_text(
      data = df_edges_cfa,
      ggplot2::aes(x = (factor_x + item_x) / 2, y = .data$yend,
                   label = sprintf("%.2f", .data$lam)),
      size = 2.5, color = "gray40", nudge_y = 0.25
    ) +
    ggplot2::coord_cartesian(xlim = c(0, 1),
                              ylim = c(0.2, J + 0.8)) +
    ggplot2::labs(
      title    = sprintf("LV Component (pi = %.3f)", fit$pi_L),
      subtitle = "Factor -> Indicators (edge width = loading magnitude)"
    ) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(
      plot.title      = ggplot2::element_text(face = "bold",
                                               color = palette$lv,
                                               hjust = 0.5, size = 12),
      plot.subtitle   = ggplot2::element_text(color = "gray40",
                                               hjust = 0.5, size = 9),
      legend.position = "bottom",
      plot.margin     = ggplot2::margin(10, 5, 10, 5)
    )

  # ---- GGM panel geometry (circular layout) ----
  coords <- as.data.frame(.circle_layout(J, r = 0.35)) + 0.5

  df_nodes_ggm <- data.frame(
    x = coords$x, y = coords$y,
    label = node_labels, code = short_codes
  )

  if (use_external) {
    theta_seq <- seq(pi / 2, pi / 2 + 2 * pi * (1 - 1 / J), length.out = J)
    r_ext <- 0.48
    df_nodes_ggm$lx <- 0.5 + r_ext * cos(theta_seq)
    df_nodes_ggm$ly <- 0.5 + r_ext * sin(theta_seq)
    df_nodes_ggm$ha <- ifelse(cos(theta_seq) < -0.05, 1,
                               ifelse(cos(theta_seq) > 0.05, 0, 0.5))
  }

  ut <- which(upper.tri(pcor) & pcor != 0, arr.ind = TRUE)
  df_edges_ggm <- if (nrow(ut) > 0) {
    data.frame(
      x    = coords$x[ut[, 1]], xend = coords$x[ut[, 2]],
      y    = coords$y[ut[, 1]], yend = coords$y[ut[, 2]],
      w    = abs(pcor[ut]),     pcor = pcor[ut],
      mx   = (coords$x[ut[, 1]] + coords$x[ut[, 2]]) / 2,
      my   = (coords$y[ut[, 1]] + coords$y[ut[, 2]]) / 2
    )
  } else {
    data.frame(x = numeric(0), xend = numeric(0),
               y = numeric(0), yend = numeric(0),
               w = numeric(0), pcor = numeric(0),
               mx = numeric(0), my = numeric(0))
  }

  xlim_ggm <- if (use_external) c(-0.12, 1.12) else c(0.02, 0.98)

  p_ggm <- ggplot2::ggplot() +
    {if (nrow(df_edges_ggm) > 0)
      ggplot2::geom_segment(
        data = df_edges_ggm,
        ggplot2::aes(x = .data$x, xend = .data$xend,
                     y = .data$y, yend = .data$yend,
                     linewidth = .data$w, color = .data$pcor),
        alpha = 0.80
      )} +
    {if (nrow(df_edges_ggm) > 0)
      ggplot2::scale_color_gradient2(
        low = "#D6604D", mid = "gray80", high = palette$net,
        midpoint = 0, limits = c(-1, 1),
        name = "Partial\nCorr.", guide = "colorbar"
      )} +
    ggplot2::scale_linewidth(range = c(0.3, 3.0), guide = "none") +
    ggplot2::geom_point(
      data = df_nodes_ggm,
      ggplot2::aes(x = .data$x, y = .data$y),
      size = 9, shape = 21, fill = "gray90", color = "gray30", stroke = 0.7
    ) +
    ggplot2::geom_text(
      data = df_nodes_ggm,
      ggplot2::aes(x = .data$x, y = .data$y,
                   label = if (use_external) .data$code else .data$label),
      size = if (use_external) 3.0 else 2.8,
      color = "gray20", fontface = "bold"
    ) +
    {if (use_external)
      ggplot2::geom_text(
        data = df_nodes_ggm,
        ggplot2::aes(x = .data$lx, y = .data$ly,
                     label = .data$label, hjust = .data$ha),
        size = 2.9, color = "gray25", lineheight = 0.9
      )} +
    {if (show_edge_labels && nrow(df_edges_ggm) > 0)
      ggplot2::geom_text(
        data = df_edges_ggm,
        ggplot2::aes(x = .data$mx, y = .data$my,
                     label = sprintf("%.2f", .data$pcor)),
        size = 2.2, color = "gray30"
      )} +
    ggplot2::coord_fixed(xlim = xlim_ggm, ylim = c(0.02, 0.98)) +
    ggplot2::labs(
      title    = sprintf("Network Component (pi = %.3f)", 1 - fit$pi_L),
      subtitle = "Nodes = items; edge width = |partial correlation|"
    ) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(
      plot.title      = ggplot2::element_text(face = "bold",
                                               color = palette$net,
                                               hjust = 0.5, size = 12),
      plot.subtitle   = ggplot2::element_text(color = "gray40",
                                               hjust = 0.5, size = 9),
      legend.position = "bottom",
      plot.margin     = ggplot2::margin(10, 5, 10, 5)
    )

  # ---- Mixture proportion strip ----
  df_pie <- data.frame(
    comp = c("LV", "Network"),
    prop = c(fit$pi_L, 1 - fit$pi_L),
    col  = c(palette$lv, palette$net)
  )
  df_pie$ymax <- cumsum(df_pie$prop)
  df_pie$ymin <- c(0, df_pie$ymax[-nrow(df_pie)])

  p_strip <- ggplot2::ggplot(df_pie) +
    ggplot2::geom_rect(
      ggplot2::aes(xmin = 0, xmax = 1,
                   ymin = .data$ymin, ymax = .data$ymax,
                   fill = .data$comp),
      color = "white", linewidth = 0.8
    ) +
    ggplot2::scale_fill_manual(
      values = stats::setNames(df_pie$col, df_pie$comp), guide = "none"
    ) +
    ggplot2::geom_text(
      ggplot2::aes(x = 0.5,
                   y = (.data$ymin + .data$ymax) / 2,
                   label = sprintf("%s\n%.1f%%", .data$comp,
                                   100 * .data$prop)),
      color = "white", fontface = "bold", size = 3.8
    ) +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    ggplot2::labs(title = "Mix") +
    ggplot2::theme_void(base_size = 10) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, size = 9,
                                          color = "gray30")
    )

  # ---- Combine with patchwork ----
  p_final <- patchwork::wrap_plots(p_cfa, p_strip, p_ggm,
                                    ncol   = 3,
                                    widths = c(4, 0.7, 4)) +
    patchwork::plot_annotation(
      title    = "Factor-Network Mixture Model: Component Structure",
      subtitle = sprintf(
        "N = %d | J = %d | rho = %.3f | LogLik = %.2f | BIC = %.2f | Converged: %s",
        fit$N, fit$J, fit$rho, fit$loglik, fit$BIC,
        ifelse(fit$converged, "YES", "NO")
      ),
      theme = ggplot2::theme(
        plot.title    = ggplot2::element_text(size = 14, face = "bold",
                                               hjust = 0.5),
        plot.subtitle = ggplot2::element_text(size = 9, color = "gray30",
                                               hjust = 0.5)
      )
    )

  print(p_final)
  if (!is.null(save_path)) {
    ggplot2::ggsave(save_path, p_final, width = width, height = height)
    message(sprintf("Saved: %s", save_path))
  }
  invisible(p_final)
}


#' Comprehensive Publication-Ready FNMM Results Figure
#'
#' Assembles a four-panel figure integrating the complete FNMM results:
#' Row 1 (panels A--B): CFA path diagram, mixture strip, and GGM network
#' (identical geometry to [plot_fnmm_structure()]); Row 2 (panels C--D):
#' factor loading bar chart with optional bootstrap CIs, and model
#' comparison lollipop chart.
#'
#' @param fit An object of class `"fnmm"` returned by [fnmm_fit()].
#' @param select_tab Optional data frame from [fnmm_select()]. When
#'   `NULL`, panel D is replaced by a placeholder.
#' @param boot_res Optional. Output of [fnmm_boot_se()].
#' @param labels Optional named character vector of human-readable item
#'   labels.
#' @param criterion Character. Information criterion for panel D.
#'   Default `"BIC"`.
#' @param show_edge_labels Logical. Print partial correlation values on
#'   GGM edges. Default `FALSE`.
#' @param palette Named list with `"lv"` and `"net"` colors.
#' @param save_path Character or `NULL`. If provided, saved via
#'   [ggplot2::ggsave()].
#' @param width,height Figure dimensions in inches. Defaults 14 x 10.
#'
#' @return A `patchwork` composite `ggplot` object, invisibly.
#'
#' @seealso [plot_fnmm_structure()], [plot_fnmm_summary()],
#'   [fnmm_analyze()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' plot_fnmm_publication(fit)
#' @export
plot_fnmm_publication <- function(fit,
                                   select_tab       = NULL,
                                   boot_res         = NULL,
                                   labels           = NULL,
                                   criterion        = "BIC",
                                   show_edge_labels = FALSE,
                                   palette = list(lv  = "#2166AC",
                                                  net = "#D6604D"),
                                   save_path = NULL,
                                   width = 14, height = 10) {
  stopifnot(inherits(fit, "fnmm"))

  J           <- fit$J
  item_names  <- fit$colnames
  node_labels <- if (!is.null(labels)) {
    if (is.null(names(labels))) labels else labels[item_names]
  } else item_names

  lambda       <- fit$lambda
  pcor         <- fit$pcor
  use_external <- any(nchar(node_labels) > 4)
  short_codes  <- item_names

  # ---- ROW 1: Structure panels (same geometry as plot_fnmm_structure) ----
  item_y <- seq_len(J)
  factor_x <- 0.10; item_x <- 0.48; label_x <- 0.50

  df_nodes_cfa <- data.frame(
    x = c(factor_x, rep(item_x, J)),
    y = c(mean(item_y), item_y),
    label = c("F", node_labels),
    type  = c("factor", rep("item", J))
  )
  df_edges_cfa <- data.frame(
    x = factor_x, xend = item_x - 0.02,
    y = mean(item_y), yend = item_y,
    w = abs(lambda), lam = lambda
  )

  p_cfa <- ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = df_edges_cfa,
      ggplot2::aes(x = .data$x, xend = .data$xend,
                   y = .data$y, yend = .data$yend,
                   linewidth = .data$w, color = .data$lam),
      arrow = ggplot2::arrow(length = ggplot2::unit(0.11, "inches"),
                             type = "closed"),
      alpha = 0.80
    ) +
    ggplot2::scale_color_gradient2(
      low = "#D6604D", mid = "gray70", high = palette$lv,
      midpoint = 0, limits = c(-1, 1), name = "lambda", guide = "colorbar"
    ) +
    ggplot2::scale_linewidth(range = c(0.3, 2.5), guide = "none") +
    ggplot2::geom_point(
      data = df_nodes_cfa,
      ggplot2::aes(x = .data$x, y = .data$y,
                   size = ifelse(.data$type == "factor", 8, 4),
                   fill = ifelse(.data$type == "factor",
                                 palette$lv, "gray85")),
      shape = 21, color = "gray30", stroke = 0.5
    ) +
    ggplot2::scale_size_identity() + ggplot2::scale_fill_identity() +
    ggplot2::geom_text(
      data = df_nodes_cfa[df_nodes_cfa$type == "factor", ],
      ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
      color = "white", fontface = "bold", size = 4.5
    ) +
    ggplot2::geom_text(
      data = df_nodes_cfa[df_nodes_cfa$type == "item", ],
      ggplot2::aes(x = label_x + 0.02, y = .data$y, label = .data$label),
      hjust = 0, size = 3.0, color = "gray20"
    ) +
    ggplot2::geom_text(
      data = df_edges_cfa,
      ggplot2::aes(x = (factor_x + item_x) / 2, y = .data$yend,
                   label = sprintf("%.2f", .data$lam)),
      size = 2.4, color = "gray40", nudge_y = 0.25
    ) +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0.2, J + 0.8)) +
    ggplot2::labs(
      title    = sprintf("(A) LV Component  [pi_L = %.3f]", fit$pi_L),
      subtitle = "Factor -> Indicators (edge = loading)"
    ) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(
      plot.title      = ggplot2::element_text(face = "bold", color = palette$lv,
                                               hjust = 0.5, size = 11),
      plot.subtitle   = ggplot2::element_text(color = "gray40",
                                               hjust = 0.5, size = 8),
      legend.position = "bottom",
      plot.margin     = ggplot2::margin(8, 4, 8, 4)
    )

  coords <- as.data.frame(.circle_layout(J, r = 0.35)) + 0.5
  df_nodes_ggm <- data.frame(
    x = coords$x, y = coords$y,
    label = node_labels, code = short_codes
  )
  if (use_external) {
    theta_seq <- seq(pi / 2, pi / 2 + 2 * pi * (1 - 1 / J), length.out = J)
    df_nodes_ggm$lx <- 0.5 + 0.48 * cos(theta_seq)
    df_nodes_ggm$ly <- 0.5 + 0.48 * sin(theta_seq)
    df_nodes_ggm$ha <- ifelse(cos(theta_seq) < -0.05, 1,
                               ifelse(cos(theta_seq) > 0.05, 0, 0.5))
  }
  ut <- which(upper.tri(pcor) & pcor != 0, arr.ind = TRUE)
  df_edges_ggm <- if (nrow(ut) > 0) {
    data.frame(
      x = coords$x[ut[, 1]], xend = coords$x[ut[, 2]],
      y = coords$y[ut[, 1]], yend = coords$y[ut[, 2]],
      w = abs(pcor[ut]),     pcor = pcor[ut],
      mx = (coords$x[ut[, 1]] + coords$x[ut[, 2]]) / 2,
      my = (coords$y[ut[, 1]] + coords$y[ut[, 2]]) / 2
    )
  } else {
    data.frame(x = numeric(0), xend = numeric(0), y = numeric(0),
               yend = numeric(0), w = numeric(0), pcor = numeric(0),
               mx = numeric(0), my = numeric(0))
  }
  xlim_ggm <- if (use_external) c(-0.12, 1.12) else c(0.02, 0.98)

  p_ggm <- ggplot2::ggplot() +
    {if (nrow(df_edges_ggm) > 0)
      ggplot2::geom_segment(
        data = df_edges_ggm,
        ggplot2::aes(x = .data$x, xend = .data$xend,
                     y = .data$y, yend = .data$yend,
                     linewidth = .data$w, color = .data$pcor),
        alpha = 0.80
      )} +
    {if (nrow(df_edges_ggm) > 0)
      ggplot2::scale_color_gradient2(
        low = "#D6604D", mid = "gray80", high = palette$net,
        midpoint = 0, limits = c(-1, 1),
        name = "Partial\nCorr.", guide = "colorbar"
      )} +
    ggplot2::scale_linewidth(range = c(0.3, 3.0), guide = "none") +
    ggplot2::geom_point(
      data = df_nodes_ggm,
      ggplot2::aes(x = .data$x, y = .data$y),
      size = 9, shape = 21, fill = "gray90", color = "gray30", stroke = 0.7
    ) +
    ggplot2::geom_text(
      data = df_nodes_ggm,
      ggplot2::aes(x = .data$x, y = .data$y,
                   label = if (use_external) .data$code else .data$label),
      size = if (use_external) 3.0 else 2.8,
      color = "gray20", fontface = "bold"
    ) +
    {if (use_external)
      ggplot2::geom_text(
        data = df_nodes_ggm,
        ggplot2::aes(x = .data$lx, y = .data$ly,
                     label = .data$label, hjust = .data$ha),
        size = 2.8, color = "gray25", lineheight = 0.9
      )} +
    {if (show_edge_labels && nrow(df_edges_ggm) > 0)
      ggplot2::geom_text(
        data = df_edges_ggm,
        ggplot2::aes(x = .data$mx, y = .data$my,
                     label = sprintf("%.2f", .data$pcor)),
        size = 2.1, color = "gray30"
      )} +
    ggplot2::coord_fixed(xlim = xlim_ggm, ylim = c(0.02, 0.98)) +
    ggplot2::labs(
      title    = sprintf("(B) Network Component  [pi_N = %.3f]",
                         1 - fit$pi_L),
      subtitle = "Nodes = items; edge width = |partial correlation|"
    ) +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::theme(
      plot.title      = ggplot2::element_text(face = "bold", color = palette$net,
                                               hjust = 0.5, size = 11),
      plot.subtitle   = ggplot2::element_text(color = "gray40",
                                               hjust = 0.5, size = 8),
      legend.position = "bottom",
      plot.margin     = ggplot2::margin(8, 4, 8, 4)
    )

  df_pie <- data.frame(
    comp = c("LV", "Network"),
    prop = c(fit$pi_L, 1 - fit$pi_L),
    col  = c(palette$lv, palette$net)
  )
  df_pie$ymax <- cumsum(df_pie$prop)
  df_pie$ymin <- c(0, df_pie$ymax[-nrow(df_pie)])

  p_strip <- ggplot2::ggplot(df_pie) +
    ggplot2::geom_rect(
      ggplot2::aes(xmin = 0, xmax = 1,
                   ymin = .data$ymin, ymax = .data$ymax,
                   fill = .data$comp),
      color = "white", linewidth = 0.8
    ) +
    ggplot2::scale_fill_manual(
      values = stats::setNames(df_pie$col, df_pie$comp), guide = "none"
    ) +
    ggplot2::geom_text(
      ggplot2::aes(x = 0.5,
                   y = (.data$ymin + .data$ymax) / 2,
                   label = sprintf("%s\n%.1f%%", .data$comp,
                                   100 * .data$prop)),
      color = "white", fontface = "bold", size = 3.5
    ) +
    ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    ggplot2::theme_void()

  # ---- ROW 2 LEFT: Parameter estimates ----
  se_vec <- if (!is.null(boot_res)) boot_res$se_lambda else rep(0, J)
  ci_lo  <- lambda - 1.96 * se_vec
  ci_hi  <- lambda + 1.96 * se_vec

  df_par <- data.frame(
    item   = factor(node_labels, levels = rev(node_labels)),
    lambda = lambda, psi = fit$psi,
    se = se_vec, ci_lo = ci_lo, ci_hi = ci_hi
  )

  x_hi <- max(ci_hi, na.rm = TRUE) * 1.55
  x_lo <- min(0, min(ci_lo, na.rm = TRUE) - 0.05)

  pi_subtitle <- if (!is.null(boot_res)) {
    sprintf("pi_L = %.3f (SE = %.3f,  95%% CI: [%.3f, %.3f])",
            fit$pi_L, boot_res$se_pi_L,
            boot_res$ci_pi_L[1], boot_res$ci_pi_L[2])
  } else sprintf("pi_L = %.3f", fit$pi_L)

  p_params <- ggplot2::ggplot(df_par, ggplot2::aes(x = .data$lambda,
                                                     y = .data$item)) +
    ggplot2::geom_col(fill = palette$lv, alpha = 0.75, width = 0.55) +
    {if (!is.null(boot_res))
      ggplot2::geom_errorbarh(
        ggplot2::aes(xmin = .data$ci_lo, xmax = .data$ci_hi),
        height = 0.22, linewidth = 0.7, color = "gray30"
      )} +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed",
                        color = "gray40") +
    ggplot2::geom_text(
      ggplot2::aes(x = .data$ci_hi + (x_hi - x_lo) * 0.04,
                   label = sprintf("l=%.3f  y=%.3f", .data$lambda, .data$psi)),
      hjust = 0, size = 2.7, color = "gray25"
    ) +
    ggplot2::xlim(x_lo, x_hi) +
    ggplot2::labs(
      title    = "(C) LV Component Parameters",
      subtitle = pi_subtitle,
      x = if (!is.null(boot_res))
            "Factor Loading (error bars = 95% bootstrap CI)" else
            "Factor Loading",
      y = NULL
    ) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   plot.margin = ggplot2::margin(8, 8, 8, 8))

  # ---- ROW 2 RIGHT: Model comparison ----
  if (!is.null(select_tab)) {
    df_mod         <- select_tab
    crit_vals      <- df_mod[[criterion]]
    df_mod$model_f <- factor(df_mod$model, levels = rev(df_mod$model))
    df_mod$best    <- !is.na(crit_vals) &
                        crit_vals == min(crit_vals, na.rm = TRUE)
    ref_val        <- min(crit_vals, na.rm = TRUE)

    p_model <- ggplot2::ggplot(
      df_mod,
      ggplot2::aes(x = crit_vals, y = .data$model_f)
    ) +
      ggplot2::geom_segment(
        ggplot2::aes(x = ref_val, xend = crit_vals,
                     y = .data$model_f, yend = .data$model_f,
                     color = .data$best),
        linewidth = 0.8
      ) +
      ggplot2::geom_point(ggplot2::aes(color = .data$best), size = 5) +
      ggplot2::geom_text(
        ggplot2::aes(label = sprintf("%.1f", crit_vals)),
        hjust = -0.25, size = 3.0, color = "gray25"
      ) +
      ggplot2::scale_color_manual(
        values = c("TRUE" = palette$net, "FALSE" = "gray50"),
        guide  = "none"
      ) +
      ggplot2::labs(
        title    = sprintf("(D) Model Comparison (%s)", criterion),
        subtitle = sprintf("Best model (red): %s",
                           df_mod$model[which(df_mod$best)[1]]),
        x = criterion, y = NULL
      ) +
      ggplot2::theme_bw(base_size = 10) +
      ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                     plot.margin = ggplot2::margin(8, 8, 8, 8))
  } else {
    p_model <- ggplot2::ggplot() + ggplot2::theme_void() +
      ggplot2::annotate("text", x = 0.5, y = 0.5,
                        label = "Model comparison table\nnot provided",
                        color = "gray50", size = 4, hjust = 0.5)
  }

  # ---- Assemble with patchwork ----
  row1    <- patchwork::wrap_plots(p_cfa, p_strip, p_ggm,
                                    ncol = 3, widths = c(4, 0.6, 4))
  row2    <- patchwork::wrap_plots(p_params, p_model, ncol = 2)
  p_final <- patchwork::wrap_plots(row1, row2, nrow = 2,
                                    heights = c(1.45, 1)) +
    patchwork::plot_annotation(
      title    = "Factor-Network Mixture Model: Results Summary",
      subtitle = sprintf(
        "N = %d | J = %d | rho = %.3f | LogLik = %.2f | BIC = %.2f | ICL-BIC = %.2f | Converged: %s",
        fit$N, fit$J, fit$rho, fit$loglik, fit$BIC, fit$ICL_BIC,
        ifelse(fit$converged, "YES", "NO")
      ),
      theme = ggplot2::theme(
        plot.title    = ggplot2::element_text(size = 14, face = "bold",
                                               hjust = 0.5),
        plot.subtitle = ggplot2::element_text(size = 9, color = "gray30",
                                               hjust = 0.5)
      )
    )

  print(p_final)
  if (!is.null(save_path)) {
    ggplot2::ggsave(save_path, p_final, width = width, height = height)
    message(sprintf("Saved: %s", save_path))
  }
  invisible(p_final)
}
