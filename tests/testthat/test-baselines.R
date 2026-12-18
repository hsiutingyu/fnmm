test_that("fit_cfa returns an fnmm_cfa object with fit indices", {
  s   <- make_small()
  cfa <- fit_cfa(s$data)
  expect_s3_class(cfa, "fnmm_cfa")
  expect_length(cfa$lambda, 5)
  expect_true(all(c("CFI", "TLI", "RMSEA", "SRMR") %in% names(cfa$fit_indices)))
})

test_that("fit_ggm returns an fnmm_ggm object", {
  s   <- make_small()
  ggm <- fit_ggm(s$data, rho = 0.10)
  expect_s3_class(ggm, "fnmm_ggm")
  expect_equal(dim(ggm$pcor), c(5, 5))
  expect_true(ggm$n_edges >= 0)
})
