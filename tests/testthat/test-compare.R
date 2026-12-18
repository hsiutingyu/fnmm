test_that("fnmm_ebic adds 4 * gamma * edges * log(J) and re-selects the penalty", {
  s <- make_small()
  p <- fnmm_rho_path(s$data, rho_grid = c(0.20, 0.10, 0.05), n_starts_first = 1,
                     n_fresh = 0, seed = 1)
  expect_s3_class(p, "fnmm_path")
  eb <- fnmm_ebic(p, gamma = 0.5)
  expect_equal(eb$table$EBIC, p$rho_table$BIC + 2 * p$rho_table$n_edges * log(5))
  expect_true(eb$rho_selected %in% c(0.20, 0.10, 0.05))
  # gamma = 0 gives the BIC selection
  expect_equal(fnmm_ebic(p, gamma = 0)$rho_selected, p$rho_selected)
  # single fit
  f <- p$fit_selected
  expect_equal(fnmm_ebic(f, gamma = 1), f$BIC + 4 * f$n_edges * log(f$J))
  expect_error(fnmm_ebic(list(a = 1)))
})

test_that("fnmm_ebic works for GGM selection tables and typed paths", {
  s <- make_small()
  g <- fit_ggm(s$data, rho = NULL, rho_grid = c(0.20, 0.10, 0.05))
  eg <- fnmm_ebic(g)
  expect_true(all(c("rho", "BIC", "EBIC") %in% names(eg$table)))
  tp <- fnmm_typed_path(s$data, c("NET", "NET"), rho_grid = c(0.20, 0.10),
                        n_starts_first = 1, n_fresh = 0, seed = 1)
  expect_s3_class(tp, "fnmm_typed_path")
  et <- fnmm_ebic(tp)
  expect_true(et$rho_selected %in% c(0.20, 0.10))
})

test_that("fnmm_attribute identifies a one-factor and a sparse-network covariance", {
  lambda <- c(0.8, 0.75, 0.7, 0.7, 0.65, 0.6)
  S_f <- tcrossprod(lambda) + diag(1 - lambda^2)
  a_f <- fnmm_attribute(S_f, n = 1000)
  expect_equal(a_f$lean, "F")
  Om <- diag(6); Om[1, 2] <- Om[2, 1] <- -0.4; Om[3, 4] <- Om[4, 3] <- -0.4
  Om[5, 6] <- Om[6, 5] <- -0.4
  a_n <- fnmm_attribute(solve(Om), n = 1000)
  expect_equal(a_n$lean, "N")
  expect_error(fnmm_attribute(S_f))            # n required
  # list input (sigma array + posteriors)
  z <- cbind(rep(c(1, 0), each = 50), rep(c(0, 1), each = 50))
  a2 <- fnmm_attribute(list(sigma = array(c(S_f, solve(Om)), c(6, 6, 2)), z = z))
  expect_equal(nrow(a2), 2L)
  expect_equal(a2$n_k, c(50, 50))
})

test_that("fnmm_compare returns the comparison table with all requested models", {
  s <- make_small()
  cmp <- fnmm_compare(s$data, rho_grid = c(0.20, 0.10), n_starts_first = 1,
                      n_fresh = 0, rivals = list(FF = c("LV", "LV")),
                      mclust_K = 1:2, seed = 1)
  expect_s3_class(cmp, "fnmm_comparison")
  expect_equal(cmp$table$model, c("Pure CFA", "Pure GGM", "FNMM (F+N)",
                                  "Factor mix. (F+F)", "Saturated Gaussian",
                                  "Gaussian mix. (K=2)"))
  expect_equal(min(cmp$table$dBIC), 0)
  # the saturated Gaussian equals the unpenalized GGM in log-likelihood
  expect_equal(cmp$table$loglik[5], fit_ggm(s$data, rho = 0)$loglik, tolerance = 1e-6)
  expect_output(print(cmp), "Lowest BIC")
  expect_s3_class(fnmm_table_model(cmp), "data.frame")
  grDevices::pdf(NULL); on.exit(grDevices::dev.off(), add = TRUE)
  expect_s3_class(plot_fnmm_model_comparison(cmp), "ggplot")
})

test_that("print methods for paths and typed fits produce output", {
  s <- make_small()
  p <- fnmm_rho_path(s$data, rho_grid = c(0.20, 0.10), n_starts_first = 1,
                     n_fresh = 0, seed = 1)
  expect_output(print(p), "Selected rho")
  tf <- fnmm_fit_typed(s$data, c("LV", "NET"), rho = 0.10, n_starts = 1, seed = 1)
  expect_s3_class(tf, "fnmm_typed")
  expect_output(print(tf), "Typed structure mixture")
})

test_that("progress output can be suppressed", {
  s <- make_small()
  f <- fnmm_fit(s$data, rho = 0.10, n_starts = 1, seed = 1, verbose = FALSE)
  expect_silent(fnmm_boot_se(f, s$data, B = 2, seed = 1, verbose = FALSE))
  expect_silent(d <- fnmm_demo(N = 150, J = 4, n_starts = 1, seed = 1,
                               plots = FALSE, verbose = FALSE))
  expect_s3_class(d$fit, "fnmm")
})
