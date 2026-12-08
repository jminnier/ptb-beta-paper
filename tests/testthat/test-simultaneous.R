test_that("Sim region uses gamma from the max standardized deviation", {
  set.seed(20)
  B <- 300
  draws <- cbind(rnorm(B, 1, 0.1), rnorm(B, 2, 0.3), c(rep(0, 280), rep(0.1, 20)))
  obj <- fake_ptbreg(draws, beta = c(1, 2, 0), lambda = 1, sigma2 = 1)
  sim <- simultaneous_cr(obj, level = 0.9)
  # x3 has P0 = 0.93 >= p_high, so it is excluded from A* and set to {0}
  expect_equal(attr(sim, "active"), c("x1", "x2"))
  s <- sqrt(colMeans(sweep(draws, 2, c(1, 2, 0))^2))
  stand <- abs(sweep(draws[, 1:2], 2, c(1, 2))) / rep(s[1:2], each = B)
  gamma <- unname(quantile(apply(stand, 1, max), 0.9))
  expect_equal(attr(sim, "gamma"), gamma)
  expect_equal(sim$upper[1:2], c(1, 2) + gamma * s[1:2])
  expect_equal(c(sim$lower[3], sim$upper[3]), c(0, 0))
})

test_that("SimHDR uses alpha_s = 2(1 - Phi(gamma))", {
  set.seed(21)
  draws <- cbind(rnorm(300, 1, 0.1), rnorm(300, 2, 0.3))
  obj <- fake_ptbreg(draws, beta = c(1, 2), lambda = 1, sigma2 = 1)
  sh <- simultaneous_cr(obj, type = "simhdr")
  g <- attr(sh, "gamma")
  expect_equal(attr(sh, "alpha_s"), 2 * (1 - pnorm(g)))
  expect_equal(unique(sh$type), "simhdr")
  # wider than the marginal 95% HDR
  marg <- confint(obj, type = "hdr")
  expect_true(all(sh$upper - sh$lower > marg$upper - marg$lower))
})

test_that("SimOLS uses all OLS coefficients", {
  set.seed(22)
  init <- cbind(rnorm(200, 1, 0.1), rnorm(200, 0, 0.2))
  obj <- fake_ptbreg(init, beta = c(1, 0), draws_init = init,
                     beta_init = c(1, 0.02))
  so <- simultaneous_cr(obj, type = "simols")
  s <- apply(init, 2, sd)
  stand <- abs(sweep(init, 2, c(1, 0.02))) / rep(s, each = 200)
  g <- unname(quantile(apply(stand, 1, max), 0.95))
  expect_equal(attr(so, "gamma"), g)
  expect_equal(so$lower, c(1, 0.02) - g * s)
  expect_error(simultaneous_cr(list()), "ptbreg")
})
