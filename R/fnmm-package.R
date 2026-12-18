# ============================================================
# File:   fnmm-package.R
# Author: H.-T. Yu
# Desc:   Package-level documentation and global variable
#         declarations for R CMD check compliance.
# ============================================================

#' fnmm: Factor-Network Mixture Models
#'
#' The \pkg{fnmm} package implements the Factor-Network Mixture Model (FNMM)
#' of Yu (2026). The FNMM is a finite mixture in which the population
#' comprises a subgroup whose covariance follows a one-factor structure and
#' a subgroup whose covariance follows a sparse Gaussian graphical model,
#' with the mixing proportion and person-level component membership
#' estimated from the data. In unrestricted form the latent-variable and
#' network accounts of psychological measurement cannot be distinguished
#' from cross-sectional data; the FNMM relaxes the assumption that one
#' structure holds for every respondent and treats the composition of the
#' population as an estimable quantity. The components are
#' covariance-structure classes under a common mean vector (assumption A5
#' of the article), not claims about causal mechanisms.
#'
#' @section Estimation:
#' [fnmm_fit()] maximizes the penalized observed-data log-likelihood
#' \eqn{\ell(\theta) - N\rho\sum_{j<k}|\omega_{jk}|} by a multi-start
#' expectation-conditional-maximization (ECM) algorithm: E-step; mixing
#' proportion; common mean (closed form); exact weighted one-factor maximum
#' likelihood for the factor component; graphical lasso with penalty
#' \eqn{\rho N / N_{Net}} for the network component. The penalized
#' objective is non-decreasing over iterations (the returned
#' `min_delta_obj` audits this). The penalty is chosen along a path with
#' warm starts by BIC ([fnmm_rho_path()]), with the extended BIC as a
#' sensitivity analysis ([fnmm_ebic()]).
#'
#' @section Main functions:
#' \describe{
#'   \item{Fitting}{[fnmm()] (one call: penalty selection, fit, report),
#'     [fnmm_fit()], [fnmm_rho_path()], [fnmm_rho_select()],
#'     [fnmm_fit_typed()] and [fnmm_typed_path()] (K-component mixtures of
#'     factor-type and network-type components), [fnmm_init()].}
#'   \item{Model comparison}{[fnmm_compare()] (the comparison of the
#'     article: CFA, GGM, FNMM, factor and network mixtures, three-component
#'     FNMMs, unrestricted Gaussian mixtures), [fnmm_select()],
#'     [fnmm_ebic()], [fnmm_attribute()] (component-level attribution),
#'     [fit_cfa()], [fit_ggm()].}
#'   \item{Inference and diagnostics}{[fnmm_boot_se()],
#'     [fnmm_classify()], [fnmm_entropy()], [fnmm_iclbic()],
#'     [fnmm_report()].}
#'   \item{Simulation}{[fnmm_simulate()], [fnmm_demo()].}
#'   \item{Tables}{[fnmm_table_params()], [fnmm_table_network()],
#'     [fnmm_table_model()], [fnmm_table_classification()].}
#'   \item{Figures}{[plot_fnmm_structure()], [plot_fnmm_publication()],
#'     [plot_fnmm_dashboard()], [plot_fnmm_summary()],
#'     [plot_fnmm_factor()], [plot_fnmm_pcor_network()],
#'     [plot_fnmm_network()], [plot_fnmm_heatmap()],
#'     [plot_fnmm_loadings()], [plot_fnmm_loading_compare()],
#'     [plot_fnmm_membership()], [plot_fnmm_entropy()],
#'     [plot_fnmm_convergence()], [plot_fnmm_model_comparison()],
#'     [plot_fnmm_rho_sensitivity()].}
#'   \item{Pipelines}{[fnmm_analyze()], [fnmm_export()].}
#'   \item{Data}{[fnmm_sim], [phq_sim], [bfi_fnmm_results] (the results of
#'     the empirical illustration of the article).}
#' }
#'
#' @section Workflow of the article:
#' \enumerate{
#'   \item Fit the FNMM along a penalty grid and select the penalty by BIC:
#'     [fnmm_rho_path()]; report the profile and check the EBIC selection
#'     with [fnmm_ebic()].
#'   \item Compare the FNMM with single-structure, same-type mixture, and
#'     unrestricted mixture models: [fnmm_compare()]; examine free-mean
#'     mixture components with [fnmm_attribute()].
#'   \item Quantify uncertainty in the mixing proportion: [fnmm_boot_se()].
#'   \item Use BIC as the heterogeneity criterion and ICL-BIC and the
#'     posterior entropy as the gate for person-level classification:
#'     [fnmm_entropy()], [fnmm_classify()].
#'   \item Visualize and tabulate: `plot_fnmm_*()`, `fnmm_table_*()`.
#' }
#' The vignettes (`browseVignettes("fnmm")`) work through each step; the
#' vignette "Empirical illustration" reproduces the analysis of the
#' article.
#'
#' @section Citation:
#' Use `citation("fnmm")`.
#'
#' @references
#' Yu, H.-T. (2026). Factor-network mixture model: Distinguishing latent
#' factor and network structures in psychological measurement.
#' \emph{Psychological Methods} (conditionally accepted). Replication
#' materials: \url{https://osf.io/54ayz/}
#'
#' Biernacki, C., Celeux, G., & Govaert, G. (2000). Assessing a mixture
#' model for clustering with the integrated completed likelihood.
#' \emph{IEEE Transactions on Pattern Analysis and Machine Intelligence},
#' \emph{22}(7), 719--725. \doi{10.1109/34.865189}
#'
#' Friedman, J., Hastie, T., & Tibshirani, R. (2008). Sparse inverse
#' covariance estimation with the graphical lasso.
#' \emph{Biostatistics}, \emph{9}(3), 432--441.
#' \doi{10.1093/biostatistics/kxm045}
#'
#' Holland, P. W. (1990). The Dutch identity: A new tool for the study of
#' item response models. \emph{Psychometrika}, \emph{55}(1), 5--18.
#' \doi{10.1007/BF02294739}
#'
#' Joreskog, K. G. (1967). Some contributions to maximum likelihood factor
#' analysis. \emph{Psychometrika}, \emph{32}(4), 443--482.
#' \doi{10.1007/BF02289658}
#'
#' Marsman, M., Borsboom, D., Kruis, J., Epskamp, S., van Bork, R.,
#' Waldorp, L. J., van der Maas, H. L. J., & Maris, G. (2018). An
#' introduction to network psychometrics: Relating Ising network models to
#' item response theory models. \emph{Multivariate Behavioral Research},
#' \emph{53}(1), 15--35. \doi{10.1080/00273171.2017.1379379}
#'
#' Meng, X.-L., & Rubin, D. B. (1993). Maximum likelihood estimation via
#' the ECM algorithm: A general framework. \emph{Biometrika}, \emph{80}(2),
#' 267--278. \doi{10.1093/biomet/80.2.267}
#'
#' @keywords internal
#' @importFrom stats AIC BIC logLik coef cov2cor
#' @importFrom utils write.csv
#' @importFrom ggplot2 .data
#' @importFrom mclust mclustBIC
"_PACKAGE"

# Suppress R CMD check "no visible binding for global variable" notes.
# All ggplot2 mappings use the .data pronoun (imported from ggplot2), so these
# are belt-and-suspenders declarations for any bare names in legacy helpers.
if (getRversion() >= "2.15.1") {
  utils::globalVariables(c(
    ".", "component", "value", "criterion", "variable", "label",
    "rho", "pi_L", "n_edges", "model", "delta", "item", "loading",
    "lo", "hi", "Var1", "Var2", "Freq", "gamma_L", "class", "rank",
    "prop", "comp", "lambda", "cfa", "fnmm", "is_factor"
  ))
}
