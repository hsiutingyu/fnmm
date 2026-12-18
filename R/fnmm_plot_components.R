# ============================================================
# File:   fnmm_plot_components.R
# Author: H.-T. Yu
# Desc:   Standalone, dependency-light (ggplot2-only) plots for the
#         factor component, the network component, and applied-user
#         dashboards. None of these functions require qgraph.
# ============================================================

# Internal: resolve display labels for a set of item codes.
.resolve_labels <- function(item_names, labels) {
  if (is.null(labels)) return(item_names)
  if (is.null(names(labels))) labels else labels[item_names]
}

#' Plot the Factor (CFA) Component as a Path Diagram
#'
#' Renders a standalone one-factor path diagram using \pkg{ggplot2} only (no
#' \pkg{qgraph} dependency). A single common factor on the left is connected to
#' the observed indicators on the right; arrow width and color encode the sign
#' and magnitude of each loading. Works on the LV component of an FNMM fit or
#' on a standalone [fit_cfa()] object.
#'
#' @param x An object of class `"fnmm"` or `"fnmm_cfa"`.
#' @param labels Optional named character vector of human-readable item labels.
#' @param factor_name Character. Label for the latent factor node. Default
#'   `"F"`.
#' @param color_pos,color_neg Colors for positive and negative loadings.
#'
#' @return A `ggplot` object, invisibly.
#'
#' @seealso [plot_fnmm_pcor_network()], [plot_fnmm_structure()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' plot_fnmm_factor(fit)
#' @export
plot_fnmm_factor <- function(x, labels = NULL, factor_name = "F",
                             color_pos = "#2166AC", color_neg = "#D6604D") {
  if (inherits(x, "fnmm")) {
    lambda <- x$lambda; item_names <- x$colnames; pi_txt <- sprintf(
      "  (pi_L = %.3f)", x$pi_L)
  } else if (inherits(x, "fnmm_cfa")) {
    lambda <- x$lambda; item_names <- x$item_names; pi_txt <- ""
  } else stop("`x` must be of class 'fnmm' or 'fnmm_cfa'.")

  labs <- .resolve_labels(item_names, labels)
  J    <- length(lambda)
  item_y   <- seq_len(J)
  factor_x <- 0.08; item_x <- 0.62

  nodes  <- data.frame(
    x = c(factor_x, rep(item_x, J)),
    y = c(mean(item_y), item_y),
    label = c(factor_name, labs),
    is_factor = c(TRUE, rep(FALSE, J)),
    nsize = c(10, rep(6, J))
  )
  edges <- data.frame(
    x = factor_x, xend = item_x - 0.03,
    y = mean(item_y), yend = item_y,
    w = abs(lambda), lam = lambda,
    lab = sprintf("%.2f", lambda),
    midx = (factor_x + item_x) / 2
  )

  p <- ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = edges,
      ggplot2::aes(x = .data$x, xend = .data$xend,
                   y = .data$y, yend = .data$yend,
                   linewidth = .data$w, color = .data$lam),
      arrow = ggplot2::arrow(length = ggplot2::unit(0.10, "inches"),
                             type = "closed"), alpha = 0.85) +
    ggplot2::scale_color_gradient2(low = color_neg, mid = "gray75",
                                   high = color_pos, midpoint = 0,
                                   limits = c(-1, 1), name = "Loading") +
    ggplot2::scale_linewidth(range = c(0.3, 2.6), guide = "none") +
    ggplot2::geom_text(data = edges,
      ggplot2::aes(x = .data$midx, y = .data$yend, label = .data$lab),
      nudge_y = 0.22, size = 2.8, color = "gray35") +
    ggplot2::geom_point(data = nodes,
      ggplot2::aes(x = .data$x, y = .data$y, size = .data$nsize,
                   fill = .data$is_factor),
      shape = 21, color = "gray30", stroke = 0.6) +
    ggplot2::scale_size_identity() +
    ggplot2::scale_fill_manual(values = c("TRUE" = color_pos,
                                          "FALSE" = "gray85"), guide = "none") +
    ggplot2::geom_text(data = nodes[nodes$is_factor, ],
      ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
      color = "white", fontface = "bold", size = 4.2) +
    ggplot2::geom_text(data = nodes[!nodes$is_factor, ],
      ggplot2::aes(x = .data$x + 0.05, y = .data$y, label = .data$label),
      hjust = 0, size = 3.1, color = "gray20") +
    ggplot2::coord_cartesian(xlim = c(0, 1.1), ylim = c(0.3, J + 0.7)) +
    ggplot2::labs(title = paste0("Factor Component", pi_txt),
                  subtitle = "Common factor -> indicators (width = |loading|)") +
    ggplot2::theme_void(base_size = 12) +
    ggplot2::theme(legend.position = "bottom",
                   plot.title = ggplot2::element_text(face = "bold"))
  print(p)
  invisible(p)
}


#' Plot the Network (GGM) Component with ggplot2
#'
#' Renders the network component in a circular layout using \pkg{ggplot2} only
#' (no \pkg{qgraph} dependency). Nodes are items; edges are non-zero partial
#' correlations, with width proportional to magnitude and color encoding sign.
#' Works on the network component of an FNMM fit or on a standalone
#' [fit_ggm()] object.
#'
#' @param x An object of class `"fnmm"` or `"fnmm_ggm"`.
#' @param labels Optional named character vector of human-readable item labels.
#' @param threshold Numeric. Minimum absolute partial correlation to draw.
#'   Default `0`.
#' @param show_edge_labels Logical. Print partial correlations on edges.
#'   Default `FALSE`.
#' @param color_pos,color_neg Colors for positive and negative edges.
#'
#' @return A `ggplot` object, invisibly.
#'
#' @seealso [plot_fnmm_network()] (qgraph version), [plot_fnmm_heatmap()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' plot_fnmm_pcor_network(fit)
#' @export
plot_fnmm_pcor_network <- function(x, labels = NULL, threshold = 0,
                                   show_edge_labels = FALSE,
                                   color_pos = "#2166AC",
                                   color_neg = "#D6604D") {
  if (inherits(x, "fnmm")) {
    pcor <- x$pcor; item_names <- x$colnames; pi_txt <- sprintf(
      "  (pi_N = %.3f)", 1 - x$pi_L)
  } else if (inherits(x, "fnmm_ggm")) {
    pcor <- x$pcor; item_names <- x$item_names; pi_txt <- ""
  } else stop("`x` must be of class 'fnmm' or 'fnmm_ggm'.")

  labs   <- .resolve_labels(item_names, labels)
  J      <- length(item_names)
  coords <- as.data.frame(.circle_layout(J, r = 0.4)) + 0.5
  nodes  <- data.frame(x = coords$x, y = coords$y, label = labs)

  ut <- which(upper.tri(pcor) & abs(pcor) > threshold, arr.ind = TRUE)
  edges <- if (nrow(ut) > 0) data.frame(
    x = coords$x[ut[, 1]], xend = coords$x[ut[, 2]],
    y = coords$y[ut[, 1]], yend = coords$y[ut[, 2]],
    w = abs(pcor[ut]), pcor = pcor[ut],
    mx = (coords$x[ut[, 1]] + coords$x[ut[, 2]]) / 2,
    my = (coords$y[ut[, 1]] + coords$y[ut[, 2]]) / 2,
    lab = sprintf("%.2f", pcor[ut])
  ) else data.frame(x = numeric(0), xend = numeric(0), y = numeric(0),
                    yend = numeric(0), w = numeric(0), pcor = numeric(0),
                    mx = numeric(0), my = numeric(0), lab = character(0))

  p <- ggplot2::ggplot()
  if (nrow(edges) > 0) {
    p <- p +
      ggplot2::geom_segment(data = edges,
        ggplot2::aes(x = .data$x, xend = .data$xend,
                     y = .data$y, yend = .data$yend,
                     linewidth = .data$w, color = .data$pcor), alpha = 0.85) +
      ggplot2::scale_color_gradient2(low = color_neg, mid = "gray80",
                                     high = color_pos, midpoint = 0,
                                     limits = c(-1, 1),
                                     name = "Partial\ncorrelation") +
      ggplot2::scale_linewidth(range = c(0.3, 3), guide = "none")
    if (show_edge_labels) p <- p + ggplot2::geom_text(data = edges,
      ggplot2::aes(x = .data$mx, y = .data$my, label = .data$lab),
      size = 2.4, color = "gray30")
  }
  p <- p +
    ggplot2::geom_point(data = nodes,
      ggplot2::aes(x = .data$x, y = .data$y),
      size = 11, shape = 21, fill = "gray92", color = "gray30", stroke = 0.7) +
    ggplot2::geom_text(data = nodes,
      ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
      size = 3, fontface = "bold", color = "gray20") +
    ggplot2::coord_fixed(xlim = c(0.02, 0.98), ylim = c(0.02, 0.98)) +
    ggplot2::labs(title = paste0("Network Component", pi_txt),
                  subtitle = "Edges = non-zero partial correlations") +
    ggplot2::theme_void(base_size = 12) +
    ggplot2::theme(legend.position = "right",
                   plot.title = ggplot2::element_text(face = "bold"))
  print(p)
  invisible(p)
}


#' Compare FNMM Loadings Against a Pure One-Factor CFA
#'
#' Plots the factor loadings recovered by the FNMM LV component against those
#' from a pure one-factor CFA fitted to the full sample, as a paired (dumbbell)
#' chart. Large discrepancies indicate items whose apparent loading in a
#' single-factor model is inflated by network-structured respondents.
#'
#' @param fit An object of class `"fnmm"`.
#' @param cfa_fit Optional object of class `"fnmm_cfa"` from [fit_cfa()]. When
#'   `NULL`, a pure CFA is fitted internally to `fit$data`.
#' @param labels Optional named character vector of human-readable item labels.
#'
#' @return A `ggplot` object, invisibly.
#'
#' @seealso [fit_cfa()], [plot_fnmm_loadings()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' plot_fnmm_loading_compare(fit, cfa_fit = fit_cfa(fnmm_sim))
#' @export
plot_fnmm_loading_compare <- function(fit, cfa_fit = NULL, labels = NULL) {
  stopifnot(inherits(fit, "fnmm"))
  if (is.null(cfa_fit)) cfa_fit <- fit_cfa(fit$data)
  item_names <- fit$colnames
  labs <- .resolve_labels(item_names, labels)

  df <- data.frame(
    item = factor(labs, levels = rev(labs)),
    fnmm = as.numeric(fit$lambda),
    cfa  = as.numeric(cfa_fit$lambda[item_names])
  )
  df$diff <- df$fnmm - df$cfa

  p <- ggplot2::ggplot(df, ggplot2::aes(y = .data$item)) +
    ggplot2::geom_segment(
      ggplot2::aes(x = .data$cfa, xend = .data$fnmm,
                   yend = .data$item), color = "gray70", linewidth = 1) +
    ggplot2::geom_point(ggplot2::aes(x = .data$cfa, color = "Pure CFA"),
                        size = 3) +
    ggplot2::geom_point(ggplot2::aes(x = .data$fnmm, color = "FNMM (LV)"),
                        size = 3) +
    ggplot2::scale_color_manual(values = c("Pure CFA" = "#D6604D",
                                           "FNMM (LV)" = "#2166AC"),
                                name = NULL) +
    ggplot2::labs(title = "Loadings: FNMM LV Component vs. Pure CFA",
                  subtitle = "Gaps indicate single-factor loading inflation",
                  x = "Factor loading", y = NULL) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(legend.position = "top",
                   panel.grid.minor = ggplot2::element_blank())
  print(p)
  invisible(p)
}


#' Plot Classification Certainty (Sorted Posterior Probabilities)
#'
#' Displays each respondent's posterior probability of belonging to the LV
#' component, sorted from low to high, colored by hard assignment. A shaded
#' band marks the ambiguous region (0.15 to 0.85). Useful for judging how
#' cleanly the two structures separate.
#'
#' @param fit An object of class `"fnmm"`.
#'
#' @return A `ggplot` object, invisibly.
#'
#' @seealso [fnmm_entropy()], [plot_fnmm_membership()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' plot_fnmm_entropy(fit)
#' @export
plot_fnmm_entropy <- function(fit) {
  stopifnot(inherits(fit, "fnmm"))
  cls <- fnmm_classify(fit)
  ent <- fnmm_entropy(fit)
  df  <- cls[order(cls$gamma_L), ]
  df$rank <- seq_len(nrow(df))

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$rank, y = .data$gamma_L)) +
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf,
                      ymin = 0.15, ymax = 0.85,
                      fill = "gray85", alpha = 0.5) +
    ggplot2::geom_point(ggplot2::aes(color = .data$class), size = 1.1) +
    ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed",
                        color = "gray30") +
    ggplot2::scale_color_manual(values = c("LV" = "#2166AC",
                                           "Network" = "#D6604D"),
                                name = "Assigned") +
    ggplot2::labs(
      title = "Classification Certainty",
      subtitle = sprintf(
        "Relative entropy = %.2f (%s separation); %d ambiguous of %d",
        ent$relative_H,
        if (ent$relative_H < 0.35) "good" else "weaker",
        ent$n_ambiguous, fit$N),
      x = "Respondents (sorted by posterior probability)",
      y = "P(LV component)") +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(legend.position = "top",
                   panel.grid.minor = ggplot2::element_blank())
  print(p)
  invisible(p)
}


#' One-Call Applied Dashboard
#'
#' Assembles a six-panel \pkg{patchwork} dashboard summarizing an FNMM fit for
#' applied reporting: factor loadings, posterior membership, partial-correlation
#' heatmap, classification certainty, EM convergence, and the mixture
#' proportion. A single call produces a complete visual summary.
#'
#' @param fit An object of class `"fnmm"`.
#' @param boot_res Optional output of [fnmm_boot_se()] for loading error bars.
#' @param labels Optional named character vector of human-readable item labels.
#'
#' @return A `patchwork` composite object, invisibly.
#'
#' @seealso [plot_fnmm_summary()], [plot_fnmm_publication()]
#'
#' @examples
#' data(fnmm_sim)
#' fit <- fnmm_fit(fnmm_sim, rho = 0.10, n_starts = 2, seed = 1, verbose = FALSE)
#' plot_fnmm_dashboard(fit)
#' @export
plot_fnmm_dashboard <- function(fit, boot_res = NULL, labels = NULL) {
  stopifnot(inherits(fit, "fnmm"))
  item_names <- fit$colnames
  labs <- .resolve_labels(item_names, labels)
  cls  <- fnmm_classify(fit)
  ent  <- fnmm_entropy(fit)

  # Panel 1: loadings
  d1 <- data.frame(item = factor(labs, levels = rev(labs)),
                   lambda = as.numeric(fit$lambda),
                   se = if (!is.null(boot_res)) boot_res$se_lambda else 0)
  p1 <- ggplot2::ggplot(d1, ggplot2::aes(x = .data$lambda, y = .data$item)) +
    ggplot2::geom_col(fill = "#2166AC", alpha = 0.8, width = 0.6)
  if (!is.null(boot_res)) p1 <- p1 + ggplot2::geom_errorbarh(
    ggplot2::aes(xmin = .data$lambda - 1.96 * .data$se,
                 xmax = .data$lambda + 1.96 * .data$se),
    height = 0.25, color = "gray30")
  p1 <- p1 + ggplot2::labs(title = "A. Factor loadings", x = NULL, y = NULL) +
    ggplot2::theme_bw(base_size = 9)

  # Panel 2: membership
  p2 <- ggplot2::ggplot(cls, ggplot2::aes(x = .data$gamma_L,
                                          fill = .data$class)) +
    ggplot2::geom_histogram(bins = 35, color = "white", alpha = 0.8) +
    ggplot2::scale_fill_manual(values = c("LV" = "#2166AC",
                                          "Network" = "#D6604D"), name = NULL) +
    ggplot2::geom_vline(xintercept = 0.5, linetype = "dashed") +
    ggplot2::labs(title = sprintf("B. Membership (pi_L = %.2f)", fit$pi_L),
                  x = "P(LV)", y = NULL) +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(legend.position = "none")

  # Panel 3: pcor heatmap
  pc <- fit$pcor; diag(pc) <- NA
  long <- as.data.frame(as.table(pc))
  long$Var1 <- factor(labs[as.integer(long$Var1)], levels = labs)
  long$Var2 <- factor(labs[as.integer(long$Var2)], levels = rev(labs))
  long <- long[!is.na(long$Freq), ]
  p3 <- ggplot2::ggplot(long, ggplot2::aes(x = .data$Var1, y = .data$Var2,
                                           fill = .data$Freq)) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::scale_fill_gradient2(low = "#D6604D", mid = "white",
                                  high = "#2166AC", midpoint = 0,
                                  limits = c(-1, 1), name = "pcor") +
    ggplot2::labs(title = "C. Partial correlations", x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_size = 8) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
                   panel.grid = ggplot2::element_blank())

  # Panel 4: certainty
  d4 <- cls[order(cls$gamma_L), ]; d4$rank <- seq_len(nrow(d4))
  p4 <- ggplot2::ggplot(d4, ggplot2::aes(x = .data$rank, y = .data$gamma_L,
                                         color = .data$class)) +
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.15,
                      ymax = 0.85, fill = "gray85", alpha = 0.5) +
    ggplot2::geom_point(size = 0.8) +
    ggplot2::scale_color_manual(values = c("LV" = "#2166AC",
                                           "Network" = "#D6604D")) +
    ggplot2::labs(title = sprintf("D. Certainty (rel.H = %.2f)",
                                  ent$relative_H),
                  x = "Respondent rank", y = "P(LV)") +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(legend.position = "none")

  # Panel 5: convergence
  tr <- .conv_trace(fit)
  d5 <- data.frame(iter = seq_along(tr$y), ll = tr$y)
  p5 <- ggplot2::ggplot(d5, ggplot2::aes(x = .data$iter, y = .data$ll)) +
    ggplot2::geom_line(color = "#1b7837", linewidth = 0.9) +
    ggplot2::labs(title = sprintf("E. ECM convergence (%d it.)", fit$n_iter),
                  x = "Iteration", y = if (isTRUE(fit$rho > 0)) "Pen. log-lik" else "Log-lik") +
    ggplot2::theme_bw(base_size = 9)

  # Panel 6: mixture proportion bar
  d6 <- data.frame(comp = c("LV", "Network"),
                   prop = c(fit$pi_L, 1 - fit$pi_L))
  p6 <- ggplot2::ggplot(d6, ggplot2::aes(x = .data$prop, y = "", fill = .data$comp)) +
    ggplot2::geom_col(width = 0.5) +
    ggplot2::scale_fill_manual(values = c("LV" = "#2166AC",
                                          "Network" = "#D6604D"), name = NULL) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%s %.0f%%", .data$comp,
                                                    100 * .data$prop)),
                       position = ggplot2::position_stack(vjust = 0.5),
                       color = "white", fontface = "bold", size = 3) +
    ggplot2::labs(title = "F. Mixture proportion", x = NULL, y = NULL) +
    ggplot2::theme_void(base_size = 9) +
    ggplot2::theme(legend.position = "none",
                   plot.title = ggplot2::element_text(size = 9))

  out <- patchwork::wrap_plots(p1, p2, p3, p4, p5, p6, ncol = 3) +
    patchwork::plot_annotation(
      title = "FNMM Dashboard",
      subtitle = sprintf("N = %d | J = %d | rho = %.3f | BIC = %.1f",
                         fit$N, fit$J, fit$rho, fit$BIC),
      theme = ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold", size = 13)))
  print(out)
  invisible(out)
}
