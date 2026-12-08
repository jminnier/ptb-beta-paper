# Small simulation check of the main claim of the paper: perturbation regions
# have close to nominal coverage for nonzero coefficients and cover zero
# coefficients. Slow, so not run on CRAN.
test_that("coverage of normal and HDR regions is close to nominal", {
  skip_on_cran()
  beta0 <- c(1, 1, 0.5, 0.5, rep(0, 6))
  reps <- 200
  cov <- matrix(NA, reps, 4, dimnames = list(NULL, c("norm", "hdr", "hdr0", "q")))
  for (r in seq_len(reps)) {
    set.seed(1000 + r)
    d <- simulate_lm_data(200, beta0, rho = 0.2, sigma = 1)
    pf <- ptb_alasso(d$x, d$y, B = 200, nlambda = 200)
    covers <- function(ci, j, b) {
      sub <- ci[ci$term == paste0("x", j), ]
      any(sub$lower <= b & sub$upper >= b)
    }
    nrm <- confint(pf, type = "normal")
    hdr <- confint(pf, type = "hdr")
    q <- confint(pf, type = "quantile")
    cov[r, ] <- c(mean(vapply(1:4, function(j) covers(nrm, j, beta0[j]), TRUE)),
                  mean(vapply(1:4, function(j) covers(hdr, j, beta0[j]), TRUE)),
                  mean(vapply(5:10, function(j) covers(hdr, j, 0), TRUE)),
                  mean(vapply(1:4, function(j) covers(q, j, beta0[j]), TRUE)))
  }
  m <- colMeans(cov)
  expect_gt(m[["norm"]], 0.91)
  expect_lt(m[["norm"]], 0.99)
  expect_gt(m[["hdr"]], 0.91)
  expect_lt(m[["hdr"]], 0.99)
  expect_gt(m[["hdr0"]], 0.95)
})
