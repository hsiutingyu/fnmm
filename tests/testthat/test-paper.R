# Agreement with the results of the article (bundled in `bfi_fnmm_results`,
# computed with fnmm 1.1.0). The estimation code is unchanged since 1.1.0.

test_that("the bundled article results are internally consistent", {
  r <- bfi_fnmm_results
  expect_equal(r$settings$N, 2694)
  prof <- r$profile
  # BIC-selected penalty of the profile is the primary fit
  sel <- prof$rho[which.min(prof$BIC)]
  expect_equal(sel, r$primary$rho)
  expect_equal(prof$pi_L[prof$rho == sel], r$primary$pi_L)
  # EBIC(0.5) column follows its definition
  expect_equal(prof$EBIC, prof$BIC + 2 * prof$n_edges * log(5))
  # monotone penalized objective at every grid value
  expect_true(all(prof$min_delta_obj >= -1e-8))
  expect_equal(r$comparison$dBIC, r$comparison$BIC - min(r$comparison$BIC))
})

test_that("the primary FNMM of the article is recovered from the raw data", {
  skip_on_cran()
  skip_if_not_installed("psych")
  e <- new.env()
  utils::data("bfi", package = "psych", envir = e)
  bfi <- e$bfi
  Y <- scale(stats::na.omit(bfi[, c("N1", "N2", "N3", "N4", "N5")]))
  expect_equal(nrow(Y), 2694)
  fit <- fnmm_fit(Y, rho = 0.01, n_starts = 3, seed = 1, verbose = FALSE)
  p <- bfi_fnmm_results$primary
  expect_equal(fit$pi_L, p$pi_L, tolerance = 1e-4)
  expect_equal(fit$loglik, p$loglik, tolerance = 1e-6)    # relative tolerance
  expect_equal(fit$n_edges, p$n_edges)
  expect_equal(unname(fit$lambda), unname(p$lambda), tolerance = 1e-4)
})
