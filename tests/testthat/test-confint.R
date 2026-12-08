# Hand-made draws: x1 clearly nonzero, x2 mostly zero, x3 always zero.
make_obj <- function() {
  set.seed(10)
  B <- 400
  d1 <- rnorm(B, 1, 0.1)
  d2 <- c(rep(0, 300), rnorm(100, 0.3, 0.05))
  d3 <- rep(0, B)
  draws <- cbind(d1, d2, d3)
  init <- cbind(rnorm(B, 1, 0.1), rnorm(B, 0.2, 0.1), rnorm(B, 0, 0.1))
  fake_ptbreg(draws, beta = c(1, 0.25, 0), draws_init = init,
              beta_init = c(1, 0.2, 0.01), lambda = 1, sigma2 = 1, n = 100)
}

test_that("normal region is beta-hat +/- z sigma* or {0}", {
  obj <- make_obj()
  ci <- confint(obj, type = "normal")
  s1 <- sqrt(mean((obj$draws[, 1] - 1)^2))
  r1 <- ci[ci$term == "x1", ]
  expect_equal(c(r1$lower, r1$upper), 1 + c(-1, 1) * qnorm(0.975) * s1)
  # p_high = min(1 - sqrt(2/pi) exp(-1), 0.95) ~ 0.71 < P0 = 0.75 -> {0}
  r2 <- ci[ci$term == "x2", ]
  expect_equal(c(r2$lower, r2$upper), c(0, 0))
  expect_true(r2$contains_zero)
  expect_false(r1$contains_zero)
  expect_equal(attr(ci, "p_high"), min(1 - sqrt(2 / pi) * exp(-1), 0.95))
})

test_that("quantile, OLS and asym regions", {
  obj <- make_obj()
  q <- confint(obj, type = "quantile", level = 0.9)
  expect_equal(q$lower[1], unname(quantile(obj$draws[, 1], 0.05)))
  expect_equal(q$upper[1], unname(quantile(obj$draws[, 1], 0.95)))
  o <- confint(obj, type = "ols")
  expect_equal(o$estimate, c(1, 0.2, 0.01))
  expect_equal(o$upper[2], 0.2 + qnorm(0.975) * sd(obj$draws_init[, 2]))
  a <- confint(obj, type = "asym")
  expect_equal(c(a$lower[3], a$upper[3]), c(0, 0))   # beta-hat = 0 -> {0}
  se <- asym_se(obj)
  expect_equal(se[["x3"]], 0)
  expect_equal(a$upper[1], 1 + qnorm(0.975) * se[["x1"]])
})

test_that("parm selection and output format", {
  obj <- make_obj()
  ci <- confint(obj, parm = "x1")
  expect_equal(unique(ci$term), "x1")
  expect_equal(unique(confint(obj, parm = 2:3)$term), c("x2", "x3"))
  expect_named(ci, c("term", "estimate", "piece", "lower", "upper",
                     "contains_zero", "p0", "type", "level"))
  expect_error(confint(obj, parm = "nope"), "Unknown")
  expect_error(confint(obj, parm = 9), "indices")
  expect_error(confint(obj, level = 95), "level")
})

test_that("bias correction shifts only the continuous part", {
  obj <- make_obj()
  bc <- bias_correct(obj)
  base <- confint(obj, type = "normal")
  shifted <- confint(obj, type = "normal", bias_correct = TRUE)
  expect_equal(shifted$lower[1], base$lower[1] + bc$bias[1])
  expect_equal(shifted$estimate[1], bc$estimate_bc[1])
  expect_equal(shifted$lower[3], 0)
  expect_error(confint(obj, type = "ols", bias_correct = TRUE), "applies")
})

test_that("asym_se matches the sandwich formula", {
  set.seed(4)
  d <- simulate_lm_data(100, c(1, 0.5, 0))
  f <- alasso_fit(d$x, d$y)
  a <- which(f$beta != 0)
  xa <- scale(d$x, scale = FALSE)[, a, drop = FALSE]
  m <- solve(crossprod(xa) + diag(f$lambda / abs(f$beta_init[a] * f$beta[a]),
                                  length(a)))
  ref <- sqrt(diag(f$sigma2 * m %*% crossprod(xa) %*% m))
  expect_equal(unname(asym_se(f)[a]), unname(ref))
  expect_equal(unname(asym_se(f, sigma2 = 4)[a]), unname(ref * sqrt(4 / f$sigma2)))
  expect_error(asym_se(list()), "must come from")
})
