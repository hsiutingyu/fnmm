test_that("classification and entropy are internally consistent", {
  s   <- make_small()
  fit <- fnmm_fit(s$data, rho = 0.1, n_starts = 2, max_iter = 60,
                  tol = 1e-3, verbose = FALSE, seed = 3)
  cls <- fnmm_classify(fit)
  expect_equal(nrow(cls), fit$N)
  expect_equal(cls$gamma_L + cls$gamma_N, rep(1, fit$N), tolerance = 1e-8)

  ent <- fnmm_entropy(fit)
  expect_true(ent$H_bar >= 0 && ent$H_bar <= log(2) + 1e-8)
  expect_equal(ent$relative_H, ent$H_bar / log(2), tolerance = 1e-8)

  # ICL-BIC = BIC + 2 * entropy term
  expect_equal(fnmm_iclbic(fit), fit$ICL_BIC, tolerance = 1e-6)
})

test_that("bootstrap SEs run and return finite values", {
  s   <- make_small()
  fit <- fnmm_fit(s$data, rho = 0.1, n_starts = 2, max_iter = 50,
                  tol = 1e-3, verbose = FALSE, seed = 4)
  bs  <- fnmm_boot_se(fit, s$data, B = 8, seed = 4)
  expect_true(is.finite(bs$se_pi_L))
  expect_length(bs$se_lambda, 5)
  expect_true(bs$B_valid >= 1)
})
