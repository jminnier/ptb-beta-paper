test_that("bias correction matches Appendix A.3 by hand", {
  set.seed(30)
  B <- 200
  draws <- cbind(rnorm(B, 0.5, 0.1), -abs(rnorm(B, 0.4, 0.1)), rep(0, B))
  init <- cbind(rnorm(B, 0.55, 0.1), rnorm(B, -0.45, 0.1), rnorm(B, 0, 0.1))
  xtx <- matrix(c(100, 20, 10, 20, 100, 5, 10, 5, 100), 3)
  obj <- fake_ptbreg(draws, beta = c(0.5, -0.4, 0), draws_init = init,
                     beta_init = c(0.55, -0.45, 0.02), lambda = 2, n = 100,
                     xtx = xtx, draws_lambda = rep(c(1.5, 2.5), B / 2))
  bc <- bias_correct(obj)
  a_lam <- (xtx[1:2, 1:2] + diag(2 / c(0.55, -0.45)^2)) / 100
  ainv <- diag(solve(a_lam))
  xi1 <- quantile(init[, 1], c(0.075, 0.975))
  xi2 <- quantile(init[, 2], c(0.075, 0.975))
  ref <- 2 * c(1, -1) * ainv / (100 * c(max(abs(xi1)), max(abs(xi2))))
  expect_equal(bc$bias[1:2], unname(ref))
  expect_equal(bc$bias[3], 0)
  expect_equal(bc$estimate_bc, bc$estimate + bc$bias)
  # correction moves estimates away from zero
  expect_true(all(abs(bc$estimate_bc[1:2]) > abs(bc$estimate[1:2])))
  expect_error(bias_correct(list()), "ptbreg")
})
