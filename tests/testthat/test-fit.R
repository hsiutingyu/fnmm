test_that("fnmm_fit returns a valid fnmm object", {
  s   <- make_small()
  fit <- fnmm_fit(s$data, rho = 0.10, n_starts = 2, max_iter = 60,
                  tol = 1e-3, verbose = FALSE, seed = 1)
  expect_s3_class(fit, "fnmm")
  expect_true(fit$pi_L > 0 && fit$pi_L < 1)
  expect_true(is.finite(fit$loglik))
  expect_length(fit$lambda, 5)
  expect_equal(dim(fit$Omega), c(5, 5))
  # Information criteria follow their definitions
  expect_equal(fit$n_params, 1 + fit$J + 2 * fit$J + fit$J + fit$n_edges)
  expect_equal(fit$AIC, -2 * fit$loglik + 2 * fit$n_params, tolerance = 1e-6)
  expect_equal(fit$BIC, -2 * fit$loglik + log(fit$N) * fit$n_params,
               tolerance = 1e-6)
  # Partial correlation diagonal is 1
  expect_equal(unname(diag(fit$pcor)), rep(1, 5), tolerance = 1e-6)
})

test_that("penalized objective is non-decreasing (Proposition 4) and the audit agrees", {
  s   <- make_small()
  fit <- fnmm_fit(s$data, rho = 0.10, n_starts = 2, max_iter = 80,
                  tol = 1e-4, verbose = FALSE, seed = 2)
  expect_true(all(diff(fit$obj_trace) >= -1e-8))
  expect_true(fit$min_delta_obj >= -1e-8)
  expect_equal(fit$pen_obj, fit$loglik - fit$N * fit$rho * sum(abs(fit$Omega[upper.tri(fit$Omega)])), tolerance = 1e-8)
})

test_that("the direct one-factor CM-step matches lavaan on the weighted moment matrix", {
  skip_if_not_installed("lavaan")
  s   <- make_small(N = 400)
  f1  <- fnmm_fit(s$data, rho = 0.10, n_starts = 2, verbose = FALSE, seed = 3, lv_method = "ml")
  f2  <- fnmm_fit(s$data, rho = 0.10, n_starts = 2, verbose = FALSE, seed = 3, lv_method = "lavaan")
  expect_equal(unname(f1$lambda), unname(f2$lambda), tolerance = 1e-4)
  expect_equal(f1$loglik, f2$loglik, tolerance = 1e-4)
})

test_that("the common-mean CM-step keeps mu close to zero on centered data", {
  s   <- make_small()
  fit <- fnmm_fit(s$data, rho = 0.10, n_starts = 2, verbose = FALSE, seed = 4)
  expect_true(max(abs(fit$mu)) < 0.5)
  fit0 <- fnmm_fit(s$data, rho = 0.10, n_starts = 2, verbose = FALSE, seed = 4, mean = "fixed")
  expect_true(all(fit0$mu == 0))
})

test_that("parameter recovery is reasonable on clean data", {
  s   <- fnmm_simulate(N = 600, J = 6, pi_L = 0.6, n_edges = 3, seed = 11)
  fit <- fnmm_fit(s$data, rho = 0.10, n_starts = 4, verbose = FALSE, seed = 11)
  # pi_L is recovered to within 0.15 (label-aligned)
  recovered <- min(abs(fit$pi_L - 0.6), abs((1 - fit$pi_L) - 0.6))
  expect_lt(recovered, 0.15)
})
