test_that("component plots return ggplot/patchwork objects", {
  s   <- make_small()
  fit <- fnmm_fit(s$data, rho = 0.1, n_starts = 2, max_iter = 50,
                  tol = 1e-3, verbose = FALSE, seed = 10)
  grDevices::pdf(NULL)  # null device so print() inside plotters is silent
  on.exit(grDevices::dev.off(), add = TRUE)

  expect_s3_class(plot_fnmm_factor(fit), "ggplot")
  expect_s3_class(plot_fnmm_pcor_network(fit), "ggplot")
  expect_s3_class(plot_fnmm_loadings(fit), "ggplot")
  expect_s3_class(plot_fnmm_membership(fit), "ggplot")
  expect_s3_class(plot_fnmm_entropy(fit), "ggplot")
  expect_s3_class(plot_fnmm_convergence(fit), "ggplot")
  expect_s3_class(plot_fnmm_heatmap(fit), "ggplot")
  expect_s3_class(plot_fnmm_loading_compare(fit), "ggplot")
  expect_s3_class(plot_fnmm_structure(fit), "patchwork")
  expect_s3_class(plot_fnmm_dashboard(fit), "patchwork")
})
