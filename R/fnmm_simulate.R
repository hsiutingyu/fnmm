# ============================================================
# File:   fnmm_simulate.R
# Author: H.-T. Yu
# Desc:   General-purpose data generation from a known FNMM.
# ============================================================

#' Simulate Data from a Factor-Network Mixture Model
#'
#' Draws a sample from a two-component Factor-Network Mixture Model with a
#' user-specified or randomly generated data-generating process. A proportion
#' `pi_L` of respondents is drawn from a one-factor CFA covariance structure
#' and the remainder from a sparse Gaussian graphical model (GGM). The function
#' returns both the data and the full set of generating parameters, making it
#' suitable for Monte Carlo studies of parameter recovery, classification
#' accuracy, model selection, and power, as well as for teaching demonstrations.
#'
#' @param N Integer. Total sample size. Default `600`.
#' @param J Integer. Number of observed indicators. Default `9`.
#' @param pi_L Numeric in (0, 1). Population proportion of the latent-variable
#'   (CFA) component. Default `0.60`.
#' @param lambda Optional numeric `J`-vector of factor loadings for the LV
#'   component. When `NULL` (default), loadings are drawn from
#'   `Uniform(loadings_range)`.
#' @param loadings_range Numeric length-2 vector giving the range from which
#'   loadings are drawn when `lambda = NULL`. Default `c(0.55, 0.80)`.
#' @param psi Optional numeric `J`-vector of residual variances for the LV
#'   component. When `NULL` (default), `psi = 1 - lambda^2` (standardized
#'   indicators with unit total variance).
#' @param edges Optional specification of network edges as a three-column
#'   matrix or data frame with columns `i`, `j`, and `weight` giving target
#'   partial correlations for node pairs `(i, j)`. When supplied, `n_edges`,
#'   `edge_density`, and `edge_range` are ignored.
#' @param n_edges Optional integer number of randomly placed network edges.
#'   When `NULL` (default), `n_edges = round(edge_density * choose(J, 2))`.
#' @param edge_density Numeric in (0, 1). Expected proportion of active edges
#'   when `n_edges = NULL`. Default `0.30`.
#' @param edge_range Numeric length-2 vector giving the range of absolute
#'   target partial correlations for randomly generated edges.
#'   Default `c(0.15, 0.40)`.
#' @param item_prefix Character. Prefix for generated column names. Default
#'   `"y"` (producing `y1`, ..., `yJ`).
#' @param shuffle Logical. Randomly permute rows so that component membership
#'   is not block-ordered. Default `TRUE`.
#' @param seed Optional integer random seed for reproducibility.
#'
#' @return A named list of class `"fnmm_sim"` containing:
#'   \describe{
#'     \item{`data`}{An `N` x `J` data frame of simulated responses.}
#'     \item{`class`}{Factor of true component labels (`"LV"`/`"Network"`).}
#'     \item{`pi_L`}{The LV component proportion used.}
#'     \item{`lambda`}{Named `J`-vector of true factor loadings.}
#'     \item{`psi`}{Named `J`-vector of true residual variances.}
#'     \item{`Omega`}{`J` x `J` true network precision matrix
#'       (standardized scale).}
#'     \item{`pcor`}{`J` x `J` true partial correlation matrix.}
#'     \item{`Sigma_L`, `Sigma_N`}{True component covariance matrices.}
#'     \item{`edges`}{Data frame of the active (non-zero) network edges and
#'       their realized partial correlations.}
#'     \item{`n_lv`, `n_net`}{Realized component sample sizes.}
#'   }
#'
#' @details
#' The network covariance is standardized to a correlation scale via
#' [stats::cov2cor()] so that both components produce indicators with unit
#' marginal variance, preventing the EM algorithm from separating components
#' by scale rather than by structure. Realized partial correlations
#' (returned in `pcor` and `edges`) therefore differ slightly from the target
#' `weight` values supplied through `edges` or drawn from `edge_range`.
#'
#' @seealso [fnmm_fit()], [fnmm_demo()], [fnmm()]
#'
#' @examples
#' sim <- fnmm_simulate(N = 400, J = 6, pi_L = 0.55, seed = 1)
#' dim(sim$data)
#' table(sim$class)
#' sim$lambda
#'
#' # Recover the generating parameters
#' fit <- fnmm_fit(sim$data, rho = 0.10, n_starts = 3, verbose = FALSE, seed = 1)
#' data.frame(true = round(sim$lambda, 2), est = round(fit$lambda, 2))
#' c(true_pi_L = sim$pi_L, estimated = round(fit$pi_L, 3))
#'
#' @export
fnmm_simulate <- function(N = 600, J = 9, pi_L = 0.60,
                          lambda = NULL, loadings_range = c(0.55, 0.80),
                          psi = NULL, edges = NULL, n_edges = NULL,
                          edge_density = 0.30, edge_range = c(0.15, 0.40),
                          item_prefix = "y", shuffle = TRUE, seed = NULL) {
  stopifnot(N > 0, J >= 3, pi_L > 0, pi_L < 1)
  if (!is.null(seed)) set.seed(seed)

  item_names <- paste0(item_prefix, seq_len(J))

  # ---- LV component: one-factor CFA covariance ----
  if (is.null(lambda)) {
    lambda <- stats::runif(J, loadings_range[1], loadings_range[2])
  }
  if (length(lambda) != J) stop("`lambda` must have length J.")
  if (is.null(psi)) psi <- 1 - lambda^2
  psi     <- pmax(psi, 1e-3)
  Sigma_L <- .make_pd(.cfa_sigma(lambda, psi))

  # ---- Network component: sparse GGM precision ----
  Omega_raw <- diag(J)
  if (!is.null(edges)) {
    edges <- as.data.frame(edges)
    names(edges)[1:3] <- c("i", "j", "weight")
    for (e in seq_len(nrow(edges))) {
      i <- edges$i[e]; j <- edges$j[e]
      Omega_raw[i, j] <- Omega_raw[j, i] <- -edges$weight[e]
    }
  } else {
    if (is.null(n_edges)) n_edges <- round(edge_density * choose(J, 2))
    n_edges <- max(1L, min(as.integer(n_edges), choose(J, 2)))
    all_pairs  <- utils::combn(J, 2)
    sel        <- all_pairs[, sample(ncol(all_pairs), n_edges), drop = FALSE]
    weights    <- stats::runif(n_edges, edge_range[1], edge_range[2]) *
                    sample(c(-1, 1), n_edges, replace = TRUE)
    for (e in seq_len(n_edges)) {
      i <- sel[1, e]; j <- sel[2, e]
      Omega_raw[i, j] <- Omega_raw[j, i] <- -weights[e]
    }
  }
  # Guarantee positive definiteness, then standardize to correlation scale.
  eig_min <- min(eigen(Omega_raw, symmetric = TRUE, only.values = TRUE)$values)
  if (eig_min < 0.10) Omega_raw <- Omega_raw + diag(0.10 - eig_min, J)
  Sigma_N <- .make_pd(cov2cor(solve(Omega_raw)))
  Omega   <- solve(Sigma_N)
  pcor    <- .pcor_from_omega(Omega)
  dimnames(Sigma_L) <- dimnames(Sigma_N) <- dimnames(Omega) <-
    dimnames(pcor) <- list(item_names, item_names)
  names(lambda) <- names(psi) <- item_names

  # ---- Draw the mixed sample ----
  n_lv  <- round(N * pi_L)
  n_net <- N - n_lv
  Y_lv  <- if (n_lv  > 0) mvtnorm::rmvnorm(n_lv,  sigma = Sigma_L) else
             matrix(nrow = 0, ncol = J)
  Y_net <- if (n_net > 0) mvtnorm::rmvnorm(n_net, sigma = Sigma_N) else
             matrix(nrow = 0, ncol = J)
  Y   <- rbind(Y_lv, Y_net)
  cls <- factor(c(rep("LV", n_lv), rep("Network", n_net)),
                levels = c("LV", "Network"))
  if (shuffle) {
    ord <- sample(N)
    Y   <- Y[ord, , drop = FALSE]
    cls <- cls[ord]
  }
  colnames(Y) <- item_names
  Y <- as.data.frame(Y)

  # ---- Edge list of realized partial correlations ----
  ut <- which(upper.tri(pcor) & abs(pcor) > 1e-4, arr.ind = TRUE)
  edge_df <- if (nrow(ut) > 0) {
    df <- data.frame(
      Item_i = item_names[ut[, 1]],
      Item_j = item_names[ut[, 2]],
      Pcor   = round(pcor[ut], 4),
      stringsAsFactors = FALSE
    )
    df[order(abs(df$Pcor), decreasing = TRUE), ]
  } else {
    data.frame(Item_i = character(0), Item_j = character(0), Pcor = numeric(0))
  }

  structure(
    list(data = Y, class = cls, pi_L = pi_L,
         lambda = lambda, psi = psi, Omega = Omega, pcor = pcor,
         Sigma_L = Sigma_L, Sigma_N = Sigma_N,
         edges = edge_df, n_lv = n_lv, n_net = n_net,
         N = N, J = J),
    class = "fnmm_sim"
  )
}


#' @export
print.fnmm_sim <- function(x, ...) {
  cat(sprintf("Simulated FNMM data: N = %d (factor component %d, network component %d), J = %d\n",
              x$N, x$n_lv, x$n_net, x$J))
  cat(sprintf("  pi_L = %.3f | loadings %.2f to %.2f | network edges: %d\n",
              x$pi_L, min(x$lambda), max(x$lambda), nrow(x$edges)))
  cat("  Elements: data, class, lambda, psi, Omega, pcor, Sigma_L, Sigma_N, edges\n")
  invisible(x)
}
