# ============================================================
# File:   fnmm_compare.R
# Author: H.-T. Yu
# Desc:   Model-comparison tools of the empirical workflow of the
#         article (v1.2.0): extended BIC, the full comparison of
#         restricted and unrestricted mixtures (Table 4 of the
#         article), and component-level structural attribution of
#         unrestricted mixture components (Table 6). The computations
#         reproduce the analysis script of the article
#         (R2V1_empirical_V01.R, https://osf.io/54ayz/) exactly.
# ============================================================

#' Extended BIC for FNMM Fits, Penalty Paths, and Network Models
#'
#' Computes the extended Bayesian information criterion (EBIC; Chen & Chen,
#' 2008; Foygel & Drton, 2010) \deqn{\mathrm{EBIC}_\gamma = \mathrm{BIC} +
#' 4 \gamma E \log J,} where \eqn{E} is the number of nonzero network edges
#' (summed over network-type components) and \eqn{J} the number of items.
#' For a penalty path the EBIC is added to the profile table and the penalty
#' is re-selected by EBIC; degenerate (spurious) solutions are excluded from
#' the selection exactly as they are from BIC selection. This is the EBIC
#' sensitivity analysis of the article (Supplemental Table S5).
#'
#' @param x An object of class `"fnmm"` ([fnmm_fit()]), `"fnmm_typed"`
#'   ([fnmm_fit_typed()]), `"fnmm_path"` ([fnmm_rho_path()]),
#'   `"fnmm_typed_path"` ([fnmm_typed_path()]), or `"fnmm_ggm"`
#'   ([fit_ggm()]; with a selection table when fitted with `rho = NULL`).
#' @param gamma Numeric in \eqn{[0, 1]}. EBIC tuning parameter. Default
#'   `0.5`; `gamma = 0` returns the BIC.
#'
#' @return For a single fit, the EBIC value (numeric scalar). For a path (or
#'   a GGM fitted over a grid), a list with `rho_selected` (EBIC-selected
#'   penalty), `EBIC` (its value), `fit_selected` (the fit at that penalty;
#'   `NULL` for a GGM), `table` (the profile table with an added `EBIC`
#'   column), and `gamma`.
#'
#' @references
#' Chen, J., & Chen, Z. (2008). Extended Bayesian information criteria for
#' model selection with large model spaces. *Biometrika*, *95*(3), 759--771.
#' \doi{10.1093/biomet/asn034}
#'
#' Foygel, R., & Drton, M. (2010). Extended Bayesian information criteria
#' for Gaussian graphical models. *Advances in Neural Information Processing
#' Systems*, *23*, 604--612.
#'
#' @seealso [fnmm_rho_path()], [fnmm_compare()]
#'
#' @examples
#' data(fnmm_sim)
#' path <- fnmm_rho_path(fnmm_sim, rho_grid = c(0.20, 0.10, 0.05),
#'                       n_starts_first = 1, n_fresh = 0, seed = 1)
#' eb <- fnmm_ebic(path, gamma = 0.5)
#' eb$rho_selected
#' eb$table[, c("rho", "n_edges", "BIC", "EBIC")]
#'
#' # A single fit
#' fnmm_ebic(path$fit_selected)
#' @export
fnmm_ebic <- function(x, gamma = 0.5) {
  if (!is.numeric(gamma) || length(gamma) != 1L || gamma < 0)
    stop("`gamma` must be a single non-negative number.")
  ebic_of <- function(BIC, edges, J) BIC + 4 * gamma * edges * log(J)

  if (inherits(x, "fnmm"))
    return(ebic_of(x$BIC, x$n_edges, x$J))
  if (inherits(x, "fnmm_typed"))
    return(ebic_of(x$BIC, sum(x$edges, na.rm = TRUE), x$J))

  if (inherits(x, "fnmm_ggm")) {
    if (is.null(x$rho_table)) return(ebic_of(x$BIC, x$n_edges, x$J))
    tb <- x$rho_table
    tb$EBIC <- ebic_of(tb$BIC, tb$n_edges, x$J)
    b <- which.min(tb$EBIC)
    return(list(rho_selected = tb$rho[b], EBIC = tb$EBIC[b], fit_selected = NULL,
                table = tb, gamma = gamma))
  }

  if (inherits(x, c("fnmm_path", "fnmm_typed_path"))) {
    tb   <- x$rho_table
    okf  <- !vapply(x$fits, is.null, logical(1))
    if (!any(okf)) stop("The path contains no successful fit.")
    J    <- x$fits[[which(okf)[1]]]$J
    ed   <- if ("n_edges" %in% names(tb)) tb$n_edges else
      vapply(x$fits, function(f) if (is.null(f)) NA_real_ else
        sum(f$edges, na.rm = TRUE), numeric(1))
    e    <- ebic_of(tb$BIC, ed, J)
    tb$EBIC <- e
    if ("degenerate" %in% names(tb)) e[is.na(tb$degenerate) | tb$degenerate] <- NA
    if (all(is.na(e))) e <- tb$EBIC
    b <- which.min(e)
    return(list(rho_selected = tb$rho[b], EBIC = e[b], fit_selected = x$fits[[b]],
                table = tb, gamma = gamma))
  }
  stop("`x` must be an object returned by fnmm_fit(), fnmm_fit_typed(), ",
       "fnmm_rho_path(), fnmm_typed_path(), or fit_ggm().")
}


#' Compare Factor, Network, and Mixture Models for One Dataset
#'
#' Fits the complete set of candidate models of the article's empirical
#' workflow and returns them in one comparison table (Table 4 of the
#' article): the one-factor CFA; the GGM (penalty selected by its own BIC);
#' the two-component FNMM (penalty path with warm starts, BIC selection);
#' typed structure mixtures of other compositions (by default a factor
#' mixture F+F, a network mixture N+N, and the three-component FNMMs
#' F+N+N and F+F+N, each tuned by its own BIC on the same grid); and
#' unrestricted Gaussian mixtures with component-specific means and
#' covariance matrices (\pkg{mclust}, model "VVV"; K = 1 is the saturated
#' Gaussian model). All criteria use the uniform parameter-counting
#' convention of the article (mean parameters counted for every model).
#'
#' The models are fitted in the order of the article's analysis script, so
#' that with the same `seed`, grid, and starts the results coincide with
#' those reported in the article. The unrestricted mixtures are compared on
#' a different footing (free component means) and serve as a benchmark of
#' how much heterogeneity a common-mean model leaves unexplained.
#'
#' @param data A numeric matrix or data frame (N x J). The data are used as
#'   given (the article standardized the items first).
#' @param rho_grid Numeric vector of candidate penalties for every penalized
#'   model. Default `c(0.30, 0.20, 0.15, 0.10, 0.05, 0.02, 0.01)`.
#' @param n_starts_first,n_fresh Random starts at the first grid value and
#'   fresh random starts added to the warm start at each subsequent value
#'   (passed to [fnmm_rho_path()] and [fnmm_typed_path()]). Defaults `10`
#'   and `2` (the settings of the article).
#' @param rivals Named list of typed compositions (character vectors with
#'   entries `"LV"` and `"NET"`) fitted with [fnmm_typed_path()]. Default:
#'   F+F, N+N, F+N+N, and F+F+N. Use `list()` to omit them.
#' @param mclust_K Integer vector of component numbers for the unrestricted
#'   Gaussian mixtures (fitted with \pkg{mclust}). Default `1:3`; `NULL`
#'   omits them.
#' @param seed Optional integer seed, passed to every path (each path
#'   re-seeds the random number generator, as in the article's script).
#' @param verbose Logical. Report progress. Default `FALSE`.
#'
#' @details For N > 2,000, \pkg{mclust} initializes its EM algorithm from a
#'   hierarchical clustering of a random subset of the observations, so the
#'   unrestricted-mixture rows depend on the random number stream and on the
#'   \pkg{mclust} version. Calling `mclust::mclust.options(subset = Inf)`
#'   beforehand makes them deterministic.
#'
#' @return An object of class `"fnmm_comparison"`: a list with `table` (one
#'   row per model: `model`, `K`, `rho`, `p_eff`, `loglik`, `AIC`, `BIC`,
#'   `ICL_BIC`, `dBIC`, `edges`, `pi`), `fits` (the fitted objects: `cfa`,
#'   `ggm`, `fnmm` (the penalty path), `rivals`, `mclust`), and `settings`.
#'
#' @seealso [fnmm_select()] (a lighter comparison), [fnmm_rho_path()],
#'   [fnmm_typed_path()], [fnmm_attribute()], [fnmm_ebic()],
#'   [plot_fnmm_model_comparison()]
#'
#' @examples
#' data(fnmm_sim)
#' cmp <- fnmm_compare(fnmm_sim[1:300, 1:6], rho_grid = c(0.20, 0.10),
#'                     n_starts_first = 1, n_fresh = 0,
#'                     rivals = list(FF = c("LV", "LV")),
#'                     mclust_K = NULL, seed = 1)
#' cmp
#' \donttest{
#' # The ten models of the article (small settings; the article used 12
#' # penalty values and n_starts_first = 10, n_fresh = 2)
#' cmp_full <- fnmm_compare(fnmm_sim[, 1:6], rho_grid = c(0.20, 0.10),
#'                          n_starts_first = 1, n_fresh = 0, seed = 1)
#' cmp_full$table
#' plot_fnmm_model_comparison(cmp_full)
#' }
#' @export
fnmm_compare <- function(data,
                         rho_grid = c(0.30, 0.20, 0.15, 0.10, 0.05, 0.02, 0.01),
                         n_starts_first = 10, n_fresh = 2,
                         rivals = list(FF  = c("LV", "LV"),
                                       NN  = c("NET", "NET"),
                                       FNN = c("LV", "NET", "NET"),
                                       FFN = c("LV", "LV", "NET")),
                         mclust_K = 1:3, seed = NULL, verbose = FALSE) {
  Y <- as.matrix(data)
  if (is.null(colnames(Y))) colnames(Y) <- paste0("y", seq_len(ncol(Y)))
  N <- nrow(Y)
  vmsg <- function(...) if (verbose) message(...)
  row_of <- function(model, K, rho, ll, p, AIC, BIC, ICL, edges, pi)
    data.frame(model = model, K = K, rho = rho, p_eff = p, loglik = ll,
               AIC = AIC, BIC = BIC, ICL_BIC = ICL, edges = edges, pi = pi,
               stringsAsFactors = FALSE)
  fmt_pi <- function(p) paste(sprintf("%.3f", p), collapse = "/")
  rows <- list()

  vmsg("One-factor CFA ...")
  cfa1 <- fit_cfa(as.data.frame(Y))
  rows[[length(rows) + 1]] <- row_of("Pure CFA", 1L, NA_real_, cfa1$loglik, cfa1$n_params,
                                     cfa1$AIC, cfa1$BIC, cfa1$BIC, NA_character_, NA_character_)
  vmsg("GGM ...")
  ggm1 <- fit_ggm(Y, rho = NULL, rho_grid = rho_grid)
  rows[[length(rows) + 1]] <- row_of("Pure GGM", 1L, ggm1$rho, ggm1$loglik, ggm1$n_params,
                                     ggm1$AIC, ggm1$BIC, ggm1$BIC,
                                     as.character(ggm1$n_edges), NA_character_)
  vmsg("FNMM (F+N) penalty path ...")
  path2 <- fnmm_rho_path(Y, rho_grid = rho_grid, n_starts_first = n_starts_first,
                         n_fresh = n_fresh, seed = seed)
  prim <- path2$fit_selected
  rows[[length(rows) + 1]] <- row_of("FNMM (F+N)", 2L, path2$rho_selected, prim$loglik,
                                     prim$n_params, prim$AIC, prim$BIC, prim$ICL_BIC,
                                     as.character(prim$n_edges), sprintf("%.3f", prim$pi_L))

  rival_fits <- list()
  for (nm in names(rivals)) {
    types <- match.arg(rivals[[nm]], c("LV", "NET"), several.ok = TRUE)
    lab   <- paste(ifelse(types == "LV", "F", "N"), collapse = "+")
    model <- if (all(types == "LV")) sprintf("Factor mix. (%s)", lab) else
      if (all(types == "NET")) sprintf("Network mix. (%s)", lab) else sprintf("FNMM (%s)", lab)
    vmsg(model, " ...")
    tp <- if (any(types == "NET"))
      fnmm_typed_path(Y, types, rho_grid = rho_grid, n_starts_first = n_starts_first,
                      n_fresh = n_fresh, seed = seed)
    else fnmm_typed_path(Y, types, n_starts_first = n_starts_first, seed = seed)
    rival_fits[[nm]] <- tp
    f <- tp$fit_selected
    rows[[length(rows) + 1]] <- row_of(model, length(types), tp$rho_selected, f$loglik,
                                       f$n_params, f$AIC, f$BIC, f$ICL_BIC,
                                       if (any(types == "NET")) paste(f$edges, collapse = "/") else NA_character_,
                                       fmt_pi(f$pi))
  }

  mc <- list()
  if (length(mclust_K)) {
    Yc <- scale(Y, center = TRUE, scale = FALSE); attr(Yc, "scaled:center") <- NULL
    for (K in mclust_K) {
      vmsg(sprintf("Unrestricted Gaussian mixture, K = %d ...", K))
      m <- .mclust_vvv(Yc, K)
      if (is.null(m)) next
      EN  <- if (K == 1) 0 else {
        G <- pmin(pmax(m$z, 1e-12), 1 - 1e-12); -sum(G * log(G)) }
      bic <- -2 * m$loglik + log(N) * m$df
      mc[[paste0("K", K)]] <- m
      rows[[length(rows) + 1]] <- row_of(
        if (K == 1) "Saturated Gaussian" else sprintf("Gaussian mix. (K=%d)", K),
        as.integer(K), NA_real_, m$loglik, m$df, -2 * m$loglik + 2 * m$df, bic,
        bic + 2 * EN, NA_character_, if (K == 1) NA_character_ else fmt_pi(m$parameters$pro))
    }
  }

  tab <- do.call(rbind, rows)
  tab$dBIC <- tab$BIC - min(tab$BIC, na.rm = TRUE)
  tab <- tab[, c("model", "K", "rho", "p_eff", "loglik", "AIC", "BIC", "ICL_BIC",
                 "dBIC", "edges", "pi")]
  rownames(tab) <- NULL
  structure(list(table = tab,
                 fits = list(cfa = cfa1, ggm = ggm1, fnmm = path2, rivals = rival_fits,
                             mclust = mc),
                 settings = list(rho_grid = rho_grid, n_starts_first = n_starts_first,
                                 n_fresh = n_fresh, seed = seed, N = N, J = ncol(Y))),
            class = "fnmm_comparison")
}


#' @export
print.fnmm_comparison <- function(x, digits = 2, ...) {
  cat("FNMM model comparison (N = ", x$settings$N, ", J = ", x$settings$J, ")\n", sep = "")
  tb <- x$table
  for (col in c("loglik", "AIC", "BIC", "ICL_BIC", "dBIC"))
    tb[[col]] <- round(tb[[col]], digits)
  print(tb, row.names = FALSE)
  best <- x$table$model[which.min(x$table$BIC)]
  cat(sprintf("Lowest BIC: %s\n", best))
  invisible(x)
}


#' Component-Level Structural Attribution of Mixture Components
#'
#' For each component of an unrestricted Gaussian mixture (or for a single
#' covariance matrix), compares a one-factor structure, a sparse network
#' structure (graphical lasso, penalty selected by the component's own BIC
#' over `rho_grid`), and the saturated covariance by BIC computed with the
#' component's effective sample size. This is the attribution analysis of
#' the article (Table 6), which asks whether the heterogeneity captured by
#' free-mean mixture components is structural (factor versus network) or a
#' matter of level (severity strata).
#'
#' @param x Either a covariance matrix (J x J), an object returned by
#'   [mclust::Mclust()], or a list with elements `sigma` (J x J x K array),
#'   `z` (N x K posterior matrix), and optionally `pro` and `mean` (J x K).
#' @param n Effective sample size; required when `x` is a covariance matrix
#'   and ignored otherwise (the component sizes are the column sums of the
#'   posterior matrix).
#' @param rho_grid Numeric vector of candidate penalties for the network
#'   structure. Default: the grid of the article,
#'   `c(0.30, 0.20, 0.15, 0.10, 0.075, 0.05, 0.04, 0.03, 0.02, 0.01, 0.005, 0)`.
#'
#' @return A data frame with one row per component and columns `K`, `comp`,
#'   `pi_k`, `n_k`, `mean_sum`, `mean_norm` (component mean summaries; `NA`
#'   for a covariance matrix), `BIC_F` (one-factor; 2J parameters), `BIC_N`
#'   (network; J + edges parameters), `rho_N`, `edges_N`, `BIC_Sat`
#'   (saturated; J(J + 1)/2 parameters), `heywood_adj` (a unique variance at
#'   its lower bound), `pref` (lowest of the three BICs) and `lean` (lower
#'   of factor and network).
#'
#' @seealso [fnmm_compare()]
#'
#' @examples
#' # A single covariance matrix: one-factor structure
#' lambda <- c(0.8, 0.7, 0.7, 0.6, 0.6)
#' S <- tcrossprod(lambda) + diag(1 - lambda^2)
#' fnmm_attribute(S, n = 500)
#'
#' # Components of an unrestricted Gaussian mixture
#' # (the unrestricted mixtures stored by fnmm_compare() can be used directly)
#' data(fnmm_sim)
#' cmp <- fnmm_compare(fnmm_sim, rho_grid = 0.10, n_starts_first = 1,
#'                     n_fresh = 0, rivals = list(), mclust_K = 2, seed = 1)
#' fnmm_attribute(cmp$fits$mclust$K2)
#' @export
fnmm_attribute <- function(x, n = NULL,
                           rho_grid = c(0.30, 0.20, 0.15, 0.10, 0.075, 0.05, 0.04,
                                        0.03, 0.02, 0.01, 0.005, 0)) {
  if (is.matrix(x) && length(dim(x)) == 2L) {
    if (is.null(n)) stop("`n` (effective sample size) is required for a covariance matrix.")
    return(cbind(data.frame(K = 1L, comp = 1L, pi_k = NA_real_, n_k = n,
                            mean_sum = NA_real_, mean_norm = NA_real_),
                 .attribute_comp(x, n, rho_grid)))
  }
  if (inherits(x, "Mclust")) {
    sig <- x$parameters$variance$sigma; z <- x$z
    pro <- x$parameters$pro; mu <- x$parameters$mean
  } else if (is.list(x) && !is.null(x$sigma) && !is.null(x$z)) {
    sig <- x$sigma; z <- x$z; pro <- x$pro; mu <- x$mean
  } else stop("`x` must be a covariance matrix, an Mclust fit, or a list with `sigma` and `z`.")
  K <- dim(sig)[3]
  if (is.null(pro)) pro <- colMeans(z)
  mu <- if (is.null(mu)) matrix(NA_real_, dim(sig)[1], K) else as.matrix(mu)
  out <- lapply(seq_len(K), function(k) {
    nk <- sum(z[, k])
    cbind(data.frame(K = K, comp = k, pi_k = pro[k], n_k = nk,
                     mean_sum = sum(mu[, k]), mean_norm = sqrt(sum(mu[, k]^2))),
          .attribute_comp(sig[, , k], nk, rho_grid))
  })
  do.call(rbind, out)
}

# Unrestricted Gaussian mixture (mclust model "VVV") with K components.
# mclust::Mclust() evaluates a call to mclustBIC() in the caller's frame; the
# import of mclustBIC into the package namespace makes that call resolvable
# without attaching mclust (in fnmm 1.1.0, fnmm_select() silently dropped the
# unrestricted mixtures unless mclust was attached).
.mclust_vvv <- function(Y, K) {
  tryCatch(mclust::Mclust(Y, G = K, modelNames = "VVV", verbose = FALSE),
           error = function(e) NULL)
}

# One component: one-factor vs sparse network vs saturated, by BIC.
.attribute_comp <- function(Sk, nk, rho_grid) {
  J  <- ncol(Sk)
  ll_of <- function(Sm, n) -n / 2 * (J * log(2 * pi) + determinant(Sm)$modulus[1] +
                                       sum(diag(solve(Sm) %*% Sk)))
  Sk <- (Sk + t(Sk)) / 2
  f1 <- .ml_onefactor(Sk)                       # bounded one-factor ML (psi >= 1e-3 * diag)
  S1 <- .make_pd(.cfa_sigma(f1$lambda, f1$psi))
  BIC_F <- -2 * ll_of(S1, nk) + log(nk) * 2 * J
  cand <- lapply(sort(rho_grid, decreasing = TRUE), function(r) {
    g <- .glasso_safe(Sk, rho = r); if (is.null(g)) return(NULL)
    Om <- .make_pd((g$wi + t(g$wi)) / 2); ed <- .count_edges(Om)
    Sg <- .make_pd(tryCatch(solve(Om), error = function(e) MASS::ginv(Om)))
    data.frame(rho = r, edges = ed, BIC = -2 * ll_of(Sg, nk) + log(nk) * (J + ed))
  })
  cand <- do.call(rbind, cand); bN <- which.min(cand$BIC)
  BIC_SAT <- -2 * ll_of(Sk, nk) + log(nk) * J * (J + 1) / 2
  data.frame(BIC_F = BIC_F, BIC_N = cand$BIC[bN], rho_N = cand$rho[bN],
             edges_N = cand$edges[bN], BIC_Sat = BIC_SAT,
             heywood_adj = any(f1$psi <= 1.01e-3 * diag(Sk)),
             pref = c("F", "N", "Sat")[which.min(c(BIC_F, cand$BIC[bN], BIC_SAT))],
             lean = c("F", "N")[which.min(c(BIC_F, cand$BIC[bN]))],
             stringsAsFactors = FALSE)
}


# ---------------------------------------------------------------------------
# Print methods for path and typed-mixture objects
# ---------------------------------------------------------------------------

#' @export
print.fnmm_path <- function(x, ...) {
  cat("FNMM penalty path (", nrow(x$rho_table), " values; selection by ",
      x$criterion, ")\n", sep = "")
  cols <- intersect(c("rho", "pi_L", "n_edges", "loglik", "BIC", "ICL_BIC",
                      "ARI_next", "converged", "degenerate", "start_type"),
                    names(x$rho_table))
  print(x$rho_table[, cols], row.names = FALSE, digits = 6)
  cat(sprintf("Selected rho = %s%s\n", format(x$rho_selected),
              if (isTRUE(x$at_boundary)) "  (at a grid boundary: consider extending the grid)" else ""))
  invisible(x)
}

#' @export
print.fnmm_typed_path <- function(x, ...) {
  types <- x$fit_selected$types
  cat("Typed structure mixture (", paste(ifelse(types == "LV", "F", "N"), collapse = "+"),
      ") over a penalty path\n", sep = "")
  print(x$rho_table, row.names = FALSE, digits = 6)
  if (!is.na(x$rho_selected))
    cat(sprintf("Selected rho = %s%s\n", format(x$rho_selected),
                if (isTRUE(x$at_boundary)) "  (at a grid boundary)" else ""))
  invisible(x)
}

#' @export
print.fnmm_typed <- function(x, ...) {
  cat("Typed structure mixture (", paste(ifelse(x$types == "LV", "F", "N"), collapse = "+"),
      "), N = ", x$N, ", J = ", x$J, ", rho = ", format(x$rho), "\n", sep = "")
  cat(sprintf("  Mixing proportions: %s\n", paste(sprintf("%.4f", x$pi), collapse = " / ")))
  cat(sprintf("  Network edges:      %s\n", paste(ifelse(is.na(x$edges), "-", x$edges), collapse = " / ")))
  cat(sprintf("  Log-likelihood: %.4f | AIC: %.2f | BIC: %.2f | ICL-BIC: %.2f | p = %d\n",
              x$loglik, x$AIC, x$BIC, x$ICL_BIC, as.integer(x$n_params)))
  cat(sprintf("  Converged: %s (iter = %d) | degenerate: %s\n",
              x$converged, x$n_iter, x$degenerate))
  invisible(x)
}
