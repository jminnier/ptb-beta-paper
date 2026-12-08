dat <- local({
  set.seed(11)
  simulate_lm_data(150, beta = c(1, 0.5, 0, 0, 0))
})

test_that("ptb_alasso returns draws of the right shape", {
  set.seed(1)
  pf <- ptb_alasso(dat$x, dat$y, B = 30)
  expect_s3_class(pf, "ptbreg")
  expect_equal(dim(pf$draws), c(30, 5))
  expect_equal(dim(pf$draws_init), c(30, 5))
  expect_length(pf$draws_lambda, 30)
  expect_equal(pf$p0, colMeans(pf$draws == 0))
  expect_equal(pf$coefficients, alasso_fit(dat$x, dat$y)$beta)
  expect_equal(nobs(pf), 150)
  expect_equal(dim(vcov(pf)), c(5, 5))
})

test_that("results are reproducible under set.seed", {
  set.seed(42)
  a <- ptb_alasso(dat$x, dat$y, B = 20)
  set.seed(42)
  b <- ptb_alasso(dat$x, dat$y, B = 20)
  expect_identical(a$draws, b$draws)
})

test_that("unit weights reproduce the original fit in every perturbation", {
  pf <- ptb_alasso(dat$x, dat$y, B = 3, weight_fun = function(n) rep(1, n))
  for (m in 1:3) {
    expect_equal(unname(pf$draws[m, ]), unname(pf$coefficients))
    expect_equal(unname(pf$draws_init[m, ]), unname(pf$fit$beta_init))
  }
  expect_equal(pf$draws_lambda, rep(pf$fit$lambda, 3))
})

test_that("thresholds are those of p0_thresholds()", {
  set.seed(1)
  pf <- ptb_alasso(dat$x, dat$y, B = 10)
  expect_equal(pf$thresholds, p0_thresholds(pf$fit$lambda, pf$fit$sigma2))
})

test_that("argument checks", {
  expect_error(ptb_alasso(dat$x, dat$y, family = "poisson"), "not supported")
  expect_error(ptb_alasso(dat$x, dat$y, B = 1), "at least 2")
  expect_error(ptb_alasso(dat$x, dat$y, B = 5, weight_fun = function(n) rep(-1, n)),
               "positive")
})

test_that("parallel perturbations are reproducible", {
  skip_if_not_installed("future.apply")
  skip_on_cran()
  future::plan("sequential")
  set.seed(7)
  a <- ptb_alasso(dat$x, dat$y, B = 10, parallel = TRUE)
  set.seed(7)
  b <- ptb_alasso(dat$x, dat$y, B = 10, parallel = TRUE)
  expect_identical(a$draws, b$draws)
})
