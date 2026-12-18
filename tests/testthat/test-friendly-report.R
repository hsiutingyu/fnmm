test_that("fnmm() returns an fnmm object with an interpretation", {
  s   <- make_small()
  fit <- fnmm(s$data, rho = 0.10, n_starts = 2, report = FALSE,
              verbose = FALSE, seed = 8)
  expect_s3_class(fit, "fnmm")
  expect_s3_class(fit$interpretation, "fnmm_report")
})

test_that("fnmm_report produces a non-empty narrative", {
  s   <- make_small()
  fit <- fnmm_fit(s$data, rho = 0.1, n_starts = 2, max_iter = 50,
                  tol = 1e-3, verbose = FALSE, seed = 9)
  rep <- fnmm_report(fit)
  expect_s3_class(rep, "fnmm_report")
  expect_true(length(rep$lines) > 10)
  expect_true(rep$summary$pi_L > 0 && rep$summary$pi_L < 1)
})
