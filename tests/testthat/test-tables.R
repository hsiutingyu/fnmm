test_that("table builders return data frames with expected columns", {
  s   <- make_small()
  fit <- fnmm_fit(s$data, rho = 0.1, n_starts = 2, max_iter = 50,
                  tol = 1e-3, verbose = FALSE, seed = 6)

  tp <- fnmm_table_params(fit)
  expect_true(all(c("Item", "Lambda", "Psi") %in% names(tp)))

  tn <- fnmm_table_network(fit)
  expect_s3_class(tn, "data.frame")

  tc <- fnmm_table_classification(fit)
  expect_equal(tc$Component, c("LV", "Network"))
})
