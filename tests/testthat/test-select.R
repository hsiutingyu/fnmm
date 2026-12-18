test_that("fnmm_rho_select picks a value from the grid", {
  s    <- make_small()
  grid <- c(0.05, 0.10, 0.20)
  rs   <- fnmm_rho_select(s$data, rho_grid = grid, n_starts = 2,
                          seed = 5, verbose = FALSE)
  expect_true(rs$rho_selected %in% grid)
  expect_true(all(c("rho", "pi_L", "n_edges", "BIC") %in% names(rs$rho_table)))
})

test_that("fnmm_select compares the candidate models", {
  s   <- make_small()
  sel <- fnmm_select(s$data, rho_grid = c(0.05, 0.10, 0.20), K_max = 2, n_starts = 2, seed = 7)
  expect_s3_class(sel, "data.frame")
  expect_true(any(grepl("FNMM", sel$model)))
  expect_true(all(c("loglik", "AIC", "BIC") %in% names(sel)))
})

test_that("fnmm_rho_path excludes degenerate fits and reports the audit columns", {
  s <- make_small()
  p <- fnmm_rho_path(s$data, rho_grid = c(0.20, 0.10, 0.05), n_starts_first = 2, n_fresh = 1, seed = 9)
  expect_true(all(c("degenerate", "min_var_ratio", "min_delta_obj", "start_type", "ARI_next") %in% names(p$rho_table)))
  expect_false(isTRUE(p$fit_selected$degenerate))
})
