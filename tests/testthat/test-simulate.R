test_that("fnmm_simulate returns a well-formed object", {
  s <- make_small()
  expect_s3_class(s, "fnmm_sim")
  expect_equal(dim(s$data), c(200, 5))
  expect_true(all(levels(s$class) == c("LV", "Network")))
  expect_length(s$lambda, 5)
  # Component covariances are positive definite
  expect_true(min(eigen(s$Sigma_L, only.values = TRUE)$values) > 0)
  expect_true(min(eigen(s$Sigma_N, only.values = TRUE)$values) > 0)
  # Network is standardized: unit diagonal partial-correlation matrix
  expect_equal(unname(diag(s$pcor)), rep(1, 5), tolerance = 1e-6)
})

test_that("fnmm_simulate is reproducible with a seed", {
  a <- fnmm_simulate(N = 100, J = 4, seed = 7)$data
  b <- fnmm_simulate(N = 100, J = 4, seed = 7)$data
  expect_equal(a, b)
})

test_that("custom loadings and edges are honored", {
  s <- fnmm_simulate(N = 50, J = 4, lambda = c(.8, .7, .6, .5),
                     edges = data.frame(i = 1, j = 2, weight = 0.3), seed = 1)
  expect_equal(unname(s$lambda), c(.8, .7, .6, .5))
})
