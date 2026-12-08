sim_xy <- function(n = 200, seed = 2, sigma = 1) {
  set.seed(seed)
  simulate_lm_data(n, beta = c(1, 1, 0.5, 0.5, rep(0, 6)), rho = 0.2, sigma = sigma)
}

test_that("glmnet path matches lars at the same lambda (lambda scale bridge)", {
  skip_if_not_installed("lars")
  d <- sim_xy()
  fit <- alasso_fit(d$x, d$y, keep_path = TRUE)
  xc <- scale(d$x, scale = FALSE)
  yc <- d$y - mean(d$y)
  bt <- fit$beta_init
  lf <- lars::lars(sweep(xc, 2, abs(bt), `*`), yc, type = "lasso",
                   normalize = FALSE, intercept = FALSE)
  for (k in c(25, 100, 250, 400)) {
    lam <- fit$path$lambda[k]
    ref <- coef(lf, s = lam, mode = "lambda") * abs(bt)
    expect_equal(unname(fit$path$beta[, k]), unname(ref), tolerance = 1e-7)
  }
})

test_that("case weights give the weighted least-squares adaptive lasso", {
  skip_if_not_installed("lars")
  d <- sim_xy()
  set.seed(5)
  g <- rexp(nrow(d$x))
  fit <- alasso_fit(d$x, d$y, weights = g, keep_path = TRUE)
  # Equivalent unweighted problem: weighted centering, then scale rows by sqrt(g).
  mx <- colSums(d$x * g) / sum(g)
  my <- sum(d$y * g) / sum(g)
  xw <- sweep(d$x, 2, mx) * sqrt(g)
  yw <- (d$y - my) * sqrt(g)
  expect_equal(unname(fit$beta_init), unname(coef(lm(yw ~ xw - 1))),
               tolerance = 1e-10)
  bt <- fit$beta_init
  lf <- lars::lars(sweep(xw, 2, abs(bt), `*`), yw, type = "lasso",
                   normalize = FALSE, intercept = FALSE)
  lam <- fit$path$lambda[200]
  expect_equal(unname(fit$path$beta[, 200]),
               unname(coef(lf, s = lam, mode = "lambda") * abs(bt)),
               tolerance = 1e-7)
})

test_that("intercept, sigma2 and BIC choice are consistent", {
  d <- sim_xy()
  fit <- alasso_fit(d$x, d$y, keep_path = TRUE)
  expect_equal(fit$intercept, mean(d$y) - sum(colMeans(d$x) * fit$beta))
  ols <- lm(d$y ~ d$x)
  expect_equal(fit$sigma2, summary(ols)$sigma^2)
  expect_equal(unname(fit$beta_init), unname(coef(ols)[-1]))
  expect_equal(fit$lambda, fit$path$lambda[which.min(fit$path$bic)])
  expect_equal(fit$df, sum(fit$beta != 0))
  expect_equal(names(coef(fit)), c("(Intercept)", paste0("x", 1:10)))
})

test_that("BIC tuning keeps the signals and few noise variables for large n", {
  # With omega_n = n^0.1 (the paper's choice) the BIC is mild, so an extra noise
  # variable is sometimes kept; the paper reports average model sizes near 5
  # for this design (Discussion).
  sel <- vapply(1:20, function(r) {
    d <- sim_xy(n = 1000, seed = 100 + r)
    b <- alasso_fit(d$x, d$y)$beta
    c(missed = sum(b[1:4] == 0), extra = sum(b[5:10] != 0))
  }, numeric(2))
  expect_equal(sum(sel["missed", ]), 0)
  expect_lt(mean(sel["extra", ]), 1.5)
})

test_that("omega options and ridge initial estimate work", {
  d <- sim_xy()
  f1 <- alasso_fit(d$x, d$y, omega = "min")
  f2 <- alasso_fit(d$x, d$y, omega = "logn")
  expect_equal(f1$omega_n, min(200^0.1, log(200)))
  expect_equal(f2$omega_n, log(200))
  expect_lte(f2$df, f1$df)
  fr <- alasso_fit(d$x, d$y, init = "ridge")
  expect_equal(fr$init, "ridge")
  expect_true(all(abs(fr$beta_init - f1$beta_init) < 0.05))
  # ridge works when p is close to n but OLS does not
  set.seed(3)
  xs <- matrix(rnorm(30 * 29), 30)
  ys <- xs[, 1] + rnorm(30)
  expect_error(alasso_fit(xs, ys), "ridge")
  expect_s3_class(alasso_fit(xs, ys, init = "ridge", ridge_lambda = 5), "alasso_fit")
})

test_that("input checks give informative errors", {
  d <- sim_xy()
  expect_error(alasso_fit(d$x, d$y, family = "binomial"), "not supported")
  expect_error(alasso_fit(d$x, d$y[-1]), "length")
  xna <- d$x
  xna[1, 1] <- NA
  expect_error(alasso_fit(xna, d$y), "missing")
  expect_error(alasso_fit(d$x, d$y, weights = -d$y), "nonnegative")
  expect_error(alasso_fit(data.frame(a = letters[1:3]), 1:3), "numeric")
  expect_error(alasso_fit(cbind(d$x, d$x[, 1]), d$y), "singular")
  df_fit <- alasso_fit(as.data.frame(d$x), d$y)
  expect_equal(df_fit$beta, alasso_fit(d$x, d$y)$beta)
  expect_output(print(df_fit), "Adaptive lasso fit")
})
