# ============================================================
# File:   fnmm_interface.R
# Author: H.-T. Yu
# Desc:   High-level user interface: one-call pipeline, demo,
#         and result export.
# ============================================================

#' One-Call FNMM Analysis Pipeline
#'
#' Runs a complete FNMM analysis in a single call: regularization parameter
#' selection (optional), model comparison across K = 1 CFA, K = 1 GGM, and
#' K = 2 FNMM, main model fitting, optional parametric bootstrap standard
#' errors, classification, posterior entropy, figure generation, and table
#' construction. Results can be written to disk by specifying `out_dir`.
#'
#' @param data A numeric matrix or data frame (N x J).
#' @param rho Numeric scalar. Graphical lasso penalty. When `NULL` (default),
#'   [fnmm_rho_select()] is called first and the BIC-minimizing value is used.
#' @param rho_grid Numeric vector. Candidate rho values passed to
#'   [fnmm_rho_select()] when `rho = NULL`.
#'   It is also the grid on which [fnmm_select()] tunes the GGM and the FNMM.
#'   Default `c(0.30, 0.20, 0.15, 0.10, 0.05, 0.02, 0.01)`.
#' @param n_starts Integer. Number of EM random restarts for the main fit.
#'   Default `5`.
#' @param bootstrap Logical. Whether to compute bootstrap standard errors via
#'   [fnmm_boot_se()]. Default `TRUE`. Set to `FALSE` for exploration.
#' @param B Integer. Number of bootstrap replications when `bootstrap = TRUE`.
#'   Default `200`. Use `B >= 500` for publication.
#' @param seed Optional integer random seed, passed to [fnmm_fit()] and
#'   [fnmm_boot_se()].
#' @param item_labels Optional named character vector of human-readable item
#'   labels for tables and figures. Names should match `colnames(data)`.
#' @param out_dir Optional character string. Path to an output directory.
#'   When provided, figures are saved as PDF and tables as CSV files
#'   under `out_dir/figures/` and `out_dir/tables/` respectively.
#' @param figures Logical. Create (and draw) the figures of step 6. Default
#'   `TRUE`; `FALSE` skips them (faster, for scripts and simulations).
#' @param verbose Logical. Print step-by-step progress. Default `TRUE`.
#'
#' @return A named list (returned invisibly) containing:
#'   \describe{
#'     \item{`fit`}{Object of class `"fnmm"` from [fnmm_fit()].}
#'     \item{`boot_res`}{Output of [fnmm_boot_se()], or `NULL` if
#'       `bootstrap = FALSE`.}
#'     \item{`cls`}{Data frame from [fnmm_classify()].}
#'     \item{`entropy`}{List from [fnmm_entropy()].}
#'     \item{`model_tab`}{Data frame from [fnmm_select()].}
#'     \item{`rho_tab`}{Rho selection table from [fnmm_rho_select()], or
#'       `NULL` if `rho` was supplied.}
#'     \item{`tables`}{Named list of data frames: `params`, `network`,
#'       `model`, `classif`.}
#'     \item{`figures`}{Named list of ggplot2/patchwork objects (empty when
#'       `figures = FALSE`).}
#'     \item{`rho`}{The rho value actually used.}
#'     \item{`data`}{The data matrix as passed.}
#'   }
#'
#' @details
#' The pipeline executes the following steps in sequence:
#' \enumerate{
#'   \item If `rho = NULL`, run [fnmm_rho_select()] to identify the
#'     BIC-minimizing regularization parameter over `rho_grid`.
#'   \item Run [fnmm_select()] to compare K = 1 CFA, K = 1 GGM, and K = 2
#'     FNMM (and optionally K = 3 extended mixture).
#'   \item Fit the K = 2 FNMM via [fnmm_fit()] with `n_starts` random
#'     restarts.
#'   \item If `bootstrap = TRUE`, estimate standard errors via
#'     [fnmm_boot_se()].
#'   \item Classify respondents via [fnmm_classify()] and compute posterior
#'     entropy via [fnmm_entropy()].
#'   \item Generate all diagnostic and publication-quality figures.
#'   \item Construct manuscript-ready parameter, network, model comparison,
#'     and classification tables.
#' }
#'
#' A warning is issued when the EM converges to a degenerate solution
#' (pi_L < 0.02 or pi_L > 0.98), which may indicate a poor rho choice,
#' insufficient random restarts, or unsuitable data scaling.
#'
#' @seealso [fnmm_fit()], [fnmm_rho_select()], [fnmm_select()],
#'   [fnmm_boot_se()], [fnmm_export()], [fnmm_demo()]
#'
#' @examples
#' data(fnmm_sim)
#' res <- fnmm_analyze(fnmm_sim[, 1:6], rho = 0.10,
#'                     rho_grid = c(0.20, 0.10), n_starts = 1,
#'                     bootstrap = FALSE, figures = FALSE, seed = 1,
#'                     verbose = FALSE)
#' res$tables$params
#' res$model_tab
#' # figures = TRUE (default) also draws and returns all figures, and
#' # bootstrap = TRUE adds bootstrap standard errors (see the vignettes)
#' @export
fnmm_analyze <- function(data,
                          rho         = NULL,
                          rho_grid    = c(0.30, 0.20, 0.15, 0.10, 0.05, 0.02, 0.01),
                          n_starts    = 5,
                          bootstrap   = TRUE,
                          B           = 200,
                          seed        = NULL,
                          item_labels = NULL,
                          out_dir     = NULL,
                          figures     = TRUE,
                          verbose     = TRUE) {
  data <- as.matrix(data)
  if (is.null(colnames(data))) colnames(data) <- paste0("y", seq_len(ncol(data)))

  if (!is.null(out_dir)) {
    dir.create(file.path(out_dir, "figures"), recursive = TRUE,
               showWarnings = FALSE)
    dir.create(file.path(out_dir, "tables"),  recursive = TRUE,
               showWarnings = FALSE)
  }

  .vcat <- function(...) if (verbose) cat(...)

  # ---- Step 1: Rho selection ----
  rho_tab    <- NULL
  rho_result <- NULL
  if (is.null(rho)) {
    .vcat("\n=== Step 1: Rho Selection ===\n")
    rho_result <- fnmm_rho_select(data, rho_grid = rho_grid,
                                   n_starts = 3, seed = seed,
                                   verbose = verbose)
    rho     <- rho_result$rho_selected
    rho_tab <- rho_result$rho_table
  }
  .vcat(sprintf("\nUsing rho = %.3f\n", rho))

  # ---- Step 2: Model comparison ----
  .vcat("\n=== Step 2: Model Comparison ===\n")
  # Every penalized model is tuned by its own BIC over rho_grid (v1.1.0).
  model_tab <- fnmm_select(data, rho_grid = rho_grid, K_max = 3,
                           n_starts = min(n_starts, 3), seed = seed)
  if (verbose) {
    cat("\nModel comparison:\n")
    print(model_tab)
  }

  # ---- Step 3: Main FNMM fit ----
  .vcat(sprintf("\n=== Step 3: FNMM Fit (n_starts = %d) ===\n", n_starts))
  fit <- fnmm_fit(data, rho = rho, max_iter = 300, tol = 1e-5,
                   n_starts = n_starts, verbose = verbose, seed = seed)
  if (verbose) summary(fit)

  if (fit$pi_L < 0.02 || fit$pi_L > 0.98) {
    warning("EM converged to a degenerate solution (pi_L near 0 or 1). ",
            "Consider a different rho, more random starts, or rescaled data.")
  }

  # ---- Step 4: Bootstrap SEs ----
  boot_res <- NULL
  if (bootstrap) {
    .vcat(sprintf("\n=== Step 4: Bootstrap SEs (B = %d) ===\n", B))
    boot_res <- fnmm_boot_se(fit, data, B = B, seed = seed, verbose = verbose)
  }

  # ---- Step 5: Classification and entropy ----
  .vcat("\n=== Step 5: Classification and Entropy ===\n")
  cls <- fnmm_classify(fit)
  ent <- fnmm_entropy(fit)
  if (verbose) {
    cat(sprintf("  LV:      n = %d (%.1f%%)\n",
                sum(cls$class == "LV"),      100 * mean(cls$class == "LV")))
    cat(sprintf("  Network: n = %d (%.1f%%)\n",
                sum(cls$class == "Network"), 100 * mean(cls$class == "Network")))
    cat(sprintf("  H-bar = %.4f (relative: %.3f)\n", ent$H_bar, ent$relative_H))
  }

  # ---- Step 6: Figures ----
  figs <- list()
  if (figures) {
    .vcat("\n=== Step 6: Figures ===\n")

    figs$structure <- plot_fnmm_structure(
      fit, labels = item_labels,
      save_path = if (!is.null(out_dir))
        file.path(out_dir, "figures", "fig_fnmm_structure.pdf") else NULL
    )

    figs$publication <- plot_fnmm_publication(
      fit, select_tab = model_tab, boot_res = boot_res, labels = item_labels,
      save_path = if (!is.null(out_dir))
        file.path(out_dir, "figures", "fig_fnmm_publication.pdf") else NULL
    )

    figs$summary <- plot_fnmm_summary(fit, boot_res = boot_res,
                                       labels = item_labels)
    if (!is.null(out_dir))
      ggplot2::ggsave(file.path(out_dir, "figures", "fig_fnmm_summary.pdf"),
                      figs$summary, width = 10, height = 8)

    figs$network  <- if (requireNamespace("qgraph", quietly = TRUE))
      plot_fnmm_network(fit, labels = item_labels) else
      plot_fnmm_pcor_network(fit, labels = item_labels)

    figs$loadings <- plot_fnmm_loadings(fit, boot_res = boot_res,
                                         labels = item_labels)
    if (!is.null(out_dir))
      ggplot2::ggsave(file.path(out_dir, "figures", "fig_lv_loadings.pdf"),
                      figs$loadings, width = 7, height = 5)

    figs$membership <- plot_fnmm_membership(fit)
    if (!is.null(out_dir))
      ggplot2::ggsave(file.path(out_dir, "figures", "fig_membership.pdf"),
                      figs$membership, width = 7, height = 5)

    figs$convergence <- plot_fnmm_convergence(fit)
    if (!is.null(out_dir))
      ggplot2::ggsave(file.path(out_dir, "figures", "fig_convergence.pdf"),
                      figs$convergence, width = 7, height = 4)

    figs$heatmap <- plot_fnmm_heatmap(fit, labels = item_labels)
    if (!is.null(out_dir))
      ggplot2::ggsave(file.path(out_dir, "figures", "fig_network_heatmap.pdf"),
                      figs$heatmap, width = 6, height = 6)

    figs$model_comp <- plot_fnmm_model_comparison(model_tab)
    if (!is.null(out_dir))
      ggplot2::ggsave(file.path(out_dir, "figures", "fig_model_comparison.pdf"),
                      figs$model_comp, width = 7, height = 4)

    if (!is.null(rho_tab)) {
      figs$rho_sensitivity <- plot_fnmm_rho_sensitivity(rho_tab)
      if (!is.null(out_dir))
        ggplot2::ggsave(file.path(out_dir, "figures", "fig_rho_sensitivity.pdf"),
                        figs$rho_sensitivity, width = 9, height = 4)
    }
  }

  # ---- Step 7: Tables ----
  .vcat("\n=== Step 7: Tables ===\n")
  tabs <- list(
    params  = fnmm_table_params(fit, boot_res = boot_res, labels = item_labels),
    network = fnmm_table_network(fit, labels = item_labels),
    model   = fnmm_table_model(model_tab),
    classif = fnmm_table_classification(fit)
  )

  if (!is.null(out_dir)) {
    write.csv(tabs$params,
              file.path(out_dir, "tables", "table_params.csv"),
              row.names = FALSE)
    write.csv(tabs$network,
              file.path(out_dir, "tables", "table_network_edges.csv"),
              row.names = FALSE)
    write.csv(tabs$model,
              file.path(out_dir, "tables", "table_model_comparison.csv"),
              row.names = FALSE)
    write.csv(tabs$classif,
              file.path(out_dir, "tables", "table_classification.csv"),
              row.names = FALSE)
    .vcat(sprintf("Tables saved to: %s\n", file.path(out_dir, "tables")))
  }

  # ---- Summary ----
  .vcat("\n=== ANALYSIS COMPLETE ===\n")
  .vcat(sprintf("  rho used:    %.3f\n",  rho))
  .vcat(sprintf("  pi_L:        %.4f\n",  fit$pi_L))
  if (!is.null(boot_res)) {
    .vcat(sprintf("  pi_L SE:     %.4f | 95%% CI: [%.4f, %.4f]\n",
                  boot_res$se_pi_L,
                  boot_res$ci_pi_L[1], boot_res$ci_pi_L[2]))
  }
  .vcat(sprintf("  LogLik:      %.4f\n", fit$loglik))
  .vcat(sprintf("  BIC:         %.2f\n",  fit$BIC))
  .vcat(sprintf("  n_LV: %d  n_Net: %d\n",
                sum(cls$class == "LV"), sum(cls$class == "Network")))

  invisible(list(
    fit       = fit,
    boot_res  = boot_res,
    cls       = cls,
    entropy   = ent,
    model_tab = model_tab,
    rho_tab   = rho_tab,
    tables    = tabs,
    figures   = figs,
    rho       = rho,
    data      = data
  ))
}


#' Run a Self-Contained FNMM Demonstration
#'
#' Simulates a mixed sample from a known FNMM data-generating process
#' (one-factor CFA component + sparse GGM component), fits the full suite
#' of models, and prints loading recovery statistics. Designed for package
#' exploration, teaching, and quick validation.
#'
#' @param N Integer. Total sample size. Default `600`.
#' @param J Integer. Number of indicators. Default `9` (mimicking PHQ-9).
#' @param pi_L_true Numeric. True LV component proportion. Default `0.60`.
#' @param rho Numeric. Graphical lasso penalty. Default `0.10`.
#' @param n_starts Integer. Number of EM random restarts. Default `5`.
#' @param bootstrap Logical. Whether to estimate bootstrap SEs. Default
#'   `FALSE` (for speed in interactive demos).
#' @param B Integer. Bootstrap replications if `bootstrap = TRUE`. Default
#'   `100`.
#' @param seed Optional integer random seed for reproducibility. Default
#'   `NULL`.
#' @param plots Logical. Draw the seven diagnostic figures on the current
#'   graphics device. Default `TRUE`.
#' @param verbose Logical. Print the narrated demonstration. Default `TRUE`.
#'
#' @return A named list (returned invisibly) containing:
#'   \describe{
#'     \item{`Y`}{Simulated N x J data matrix.}
#'     \item{`cfa_fit`}{Object of class `"fnmm_cfa"` from [fit_cfa()].}
#'     \item{`ggm_fit`}{Object of class `"fnmm_ggm"` from [fit_ggm()].}
#'     \item{`fit`}{Object of class `"fnmm"` from [fnmm_fit()].}
#'     \item{`boot_res`}{Bootstrap output, or `NULL`.}
#'     \item{`cls`}{Classification data frame from [fnmm_classify()].}
#'     \item{`entropy`}{Entropy list from [fnmm_entropy()].}
#'     \item{`lambda_true`}{J-vector of true factor loadings.}
#'     \item{`Omega_true`}{J x J true network precision matrix.}
#'   }
#'
#' @details
#' The data-generating process draws `round(N * pi_L_true)` observations
#' from a one-factor CFA model with loadings drawn from Uniform(0.55, 0.80)
#' and the remainder from a sparse GGM with approximately 30% of possible
#' edges active. The true component labels are used only to report loading
#' recovery; the FNMM estimation is fully unsupervised.
#'
#' @seealso [fnmm_analyze()], [fnmm_fit()], [fit_cfa()], [fit_ggm()]
#'
#' @examples
#' demo <- fnmm_demo(N = 300, J = 6, n_starts = 1, seed = 1,
#'                   plots = FALSE, verbose = FALSE)
#' demo$fit$pi_L
#' @export
fnmm_demo <- function(N = 600, J = 9, pi_L_true = 0.60, rho = 0.10,
                       n_starts = 5, bootstrap = FALSE, B = 100,
                       seed = NULL, plots = TRUE, verbose = TRUE) {
  if (!verbose) {
    cat <- function(...) invisible(NULL)
    print <- function(x, ...) invisible(x)
    summary <- function(object, ...) invisible(object)
  }
  cat("====================================================\n")
  cat("FNMM Package Demo\n")
  cat(sprintf("  N = %d | J = %d | pi_L_true = %.2f | rho = %.2f\n",
              N, J, pi_L_true, rho))
  cat("====================================================\n\n")

  if (!is.null(seed)) set.seed(seed)

  item_names <- paste0("y", seq_len(J))
  labels <- stats::setNames(paste0("Item ", seq_len(J)), item_names)

  # --- Simulate data from known FNMM ---
  # LV component: one-factor model
  lambda_true <- stats::runif(J, 0.55, 0.80)
  psi_true    <- 1 - lambda_true^2
  Sigma_L     <- tcrossprod(lambda_true) + diag(psi_true)

  # GGM component: sparse precision matrix
  Omega_true   <- diag(J)
  n_true_edges <- round(0.30 * choose(J, 2))
  edge_pairs   <- utils::combn(J, 2)[, sample(choose(J, 2), n_true_edges),
                                     drop = FALSE]
  edge_weights <- stats::runif(n_true_edges, 0.15, 0.40)
  for (e in seq_len(n_true_edges)) {
    i <- edge_pairs[1, e]; k <- edge_pairs[2, e]
    Omega_true[i, k] <- Omega_true[k, i] <- -edge_weights[e]
  }
  eig_min <- min(eigen(Omega_true, only.values = TRUE)$values)
  if (eig_min < 0.05)
    Omega_true <- Omega_true + diag(abs(eig_min) + 0.1, J)
  Omega_true <- stats::cov2cor(Omega_true)
  Sigma_N    <- .make_pd(solve(Omega_true))

  # Simulate mixed sample
  n_lv  <- round(N * pi_L_true)
  n_net <- N - n_lv
  Y_lv  <- mvtnorm::rmvnorm(n_lv,  sigma = .make_pd(Sigma_L))
  Y_net <- mvtnorm::rmvnorm(n_net, sigma = .make_pd(Sigma_N))
  Y     <- rbind(Y_lv, Y_net)[sample(N), , drop = FALSE]
  colnames(Y) <- item_names

  cat(sprintf("Simulated data: N = %d (LV: %d, Net: %d)\n\n",
              N, n_lv, n_net))

  # --- Step 1: Pure CFA ---
  cat("=== Fitting pure CFA ===\n")
  cfa_fit <- fit_cfa(Y)
  print(cfa_fit)
  cat("\n")

  # --- Step 2: Pure GGM ---
  cat("=== Fitting pure GGM ===\n")
  ggm_fit <- fit_ggm(Y, rho = rho)
  print(ggm_fit)
  cat("\n")

  # --- Step 3: FNMM ---
  cat("=== Fitting FNMM ===\n")
  fit <- fnmm_fit(Y, rho = rho, n_starts = n_starts, verbose = verbose,
                   seed = seed)
  summary(fit)
  cat("\n")

  # --- Step 4: Bootstrap SEs (optional) ---
  boot_res <- NULL
  if (bootstrap) {
    cat(sprintf("=== Bootstrap SEs (B = %d) ===\n", B))
    boot_res <- fnmm_boot_se(fit, Y, B = B, seed = seed, verbose = verbose)
    cat(sprintf("  pi_L = %.4f (SE = %.4f, 95%% CI: [%.4f, %.4f])\n",
                fit$pi_L, boot_res$se_pi_L,
                boot_res$ci_pi_L[1], boot_res$ci_pi_L[2]))
  }

  # --- Step 5: Classification and entropy ---
  cls <- fnmm_classify(fit)
  ent <- fnmm_entropy(fit)
  cat(sprintf("Classification: LV = %d (%.1f%%), Network = %d (%.1f%%)\n",
              sum(cls$class == "LV"),      100 * mean(cls$class == "LV"),
              sum(cls$class == "Network"), 100 * mean(cls$class == "Network")))
  cat(sprintf("Entropy H-bar = %.4f (relative: %.3f)\n\n",
              ent$H_bar, ent$relative_H))

  # --- Loading recovery ---
  cat("Loading recovery (true vs. FNMM estimated):\n")
  load_df <- data.frame(
    Item    = item_names,
    True    = round(lambda_true, 3),
    FNMM_LV = round(fit$lambda, 3),
    Bias    = round(fit$lambda - lambda_true, 3)
  )
  print(load_df, row.names = FALSE)
  cat(sprintf("Mean |Bias| = %.4f\n\n", mean(abs(load_df$Bias))))

  # --- Figures ---
  if (plots) {
    cat("=== Generating figures ===\n")
    cat("1. FNMM Structure Plot\n")
    plot_fnmm_structure(fit, labels = labels)
    cat("2. 4-Panel Diagnostic Summary\n")
    plot_fnmm_summary(fit, boot_res = boot_res, labels = labels)
    cat("3. Network Component (qgraph, if installed)\n")
    if (requireNamespace("qgraph", quietly = TRUE))
      plot_fnmm_network(fit, labels = labels) else plot_fnmm_pcor_network(fit, labels = labels)
    cat("4. Factor Loading Plot\n")
    plot_fnmm_loadings(fit, boot_res = boot_res, labels = labels)
    cat("5. Posterior Membership Histogram\n")
    plot_fnmm_membership(fit)
    cat("6. EM Convergence Trace\n")
    plot_fnmm_convergence(fit)
    cat("7. Partial Correlation Heatmap\n")
    plot_fnmm_heatmap(fit, labels = labels)
  }

  cat("\n====================================================\n")
  cat("Demo complete.\n")
  cat("Next steps:\n")
  cat("  result <- fnmm_analyze(mydata)                       # Full pipeline\n")
  cat("  plot_fnmm_structure(result$fit)                      # Structure plot\n")
  cat("  fnmm_table_params(result$fit, result$boot_res)       # Parameter table\n")
  cat("====================================================\n")

  invisible(list(
    Y           = Y,
    cfa_fit     = cfa_fit,
    ggm_fit     = ggm_fit,
    fit         = fit,
    boot_res    = boot_res,
    cls         = cls,
    entropy     = ent,
    lambda_true = lambda_true,
    Omega_true  = Omega_true
  ))
}


#' Export FNMM Analysis Results to Disk
#'
#' Saves all objects, tables, and figures from an [fnmm_analyze()] result list
#' to a structured output directory. The full result object is saved as an
#' `.rds` file; tables are written as CSV; ggplot2 figures are saved in one or
#' more formats; and a session information file is written for reproducibility.
#'
#' @param result Named list returned by [fnmm_analyze()].
#' @param out_dir Character string. Path to the output directory. Created
#'   recursively if it does not exist.
#' @param prefix Character string. Filename prefix for all output files.
#'   Default `"fnmm"`.
#' @param formats Character vector. Graphic device formats for figure export.
#'   Any format accepted by [ggplot2::ggsave()] is valid.
#'   Default `c("pdf", "png")`.
#'
#' @return `out_dir`, invisibly.
#'
#' @details
#' The directory structure created under `out_dir` is:
#' \preformatted{
#'   out_dir/
#'     <prefix>_results.rds
#'     <prefix>_session_info.txt
#'     figures/
#'       <prefix>_structure.(pdf|png)
#'       <prefix>_summary.(pdf|png)
#'       <prefix>_loadings.(pdf|png)
#'       <prefix>_membership.(pdf|png)
#'       <prefix>_convergence.(pdf|png)
#'       <prefix>_heatmap.(pdf|png)
#'       <prefix>_model_comp.(pdf|png)
#'     tables/
#'       <prefix>_params.csv
#'       <prefix>_network.csv
#'       <prefix>_model.csv
#'       <prefix>_classif.csv
#' }
#'
#' The `network` figure (qgraph-based) is excluded from ggplot2 export;
#' it is rendered on the active device only. The `publication` figure is
#' exported separately by [plot_fnmm_publication()] via its `save_path`
#' argument when called inside [fnmm_analyze()].
#'
#' @seealso [fnmm_analyze()]
#'
#' @examples
#' data(fnmm_sim)
#' res <- fnmm_analyze(fnmm_sim[, 1:6], rho = 0.10,
#'                     rho_grid = c(0.20, 0.10), n_starts = 1,
#'                     bootstrap = FALSE, figures = FALSE, seed = 1,
#'                     verbose = FALSE)
#' res$figures$structure <- plot_fnmm_structure(res$fit)
#' out <- file.path(tempdir(), "fnmm_export_example")
#' fnmm_export(res, out_dir = out, prefix = "demo", formats = "pdf")
#' list.files(out, recursive = TRUE)
#' unlink(out, recursive = TRUE)
#' @export
fnmm_export <- function(result, out_dir, prefix = "fnmm",
                         formats = c("pdf", "png")) {
  dir.create(file.path(out_dir, "figures"), recursive = TRUE,
             showWarnings = FALSE)
  dir.create(file.path(out_dir, "tables"),  recursive = TRUE,
             showWarnings = FALSE)

  # Save full result object
  rds_path <- file.path(out_dir, paste0(prefix, "_results.rds"))
  saveRDS(result, rds_path)
  message(sprintf("Saved: %s", rds_path))

  # Save tables as CSV
  tabs <- result$tables
  for (nm in names(tabs)) {
    csv_path <- file.path(out_dir, "tables",
                          paste0(prefix, "_", nm, ".csv"))
    write.csv(tabs[[nm]], csv_path, row.names = FALSE)
    message(sprintf("Saved: %s", csv_path))
  }

  # Figure specs: name -> list(width, height) in inches
  # The 'network' figure is qgraph-based and not a ggplot2 object; skip it.
  fig_specs <- list(
    structure   = list(w = 12, h = 7),
    publication = list(w = 14, h = 10),
    summary     = list(w = 10, h = 8),
    loadings    = list(w = 7,  h = 5),
    membership  = list(w = 7,  h = 5),
    convergence = list(w = 7,  h = 4),
    heatmap     = list(w = 6,  h = 6),
    model_comp  = list(w = 7,  h = 4),
    rho_sensitivity = list(w = 9, h = 4)
  )

  for (nm in names(fig_specs)) {
    fig <- result$figures[[nm]]
    if (is.null(fig)) next
    # Skip non-ggplot objects (e.g., qgraph output)
    if (!inherits(fig, c("gg", "ggplot", "patchwork"))) next
    for (fmt in formats) {
      fig_path <- file.path(out_dir, "figures",
                            paste0(prefix, "_", nm, ".", fmt))
      ggplot2::ggsave(fig_path, fig,
                      width  = fig_specs[[nm]]$w,
                      height = fig_specs[[nm]]$h)
      message(sprintf("Saved: %s", fig_path))
    }
  }

  # Session information
  si_path <- file.path(out_dir, paste0(prefix, "_session_info.txt"))
  writeLines(utils::capture.output(print(utils::sessionInfo())), si_path)
  message(sprintf("Saved: %s", si_path))
  message(sprintf("All outputs saved to: %s", out_dir))
  invisible(out_dir)
}
