test_that("HDR of a normal sample is close to the normal interval", {
  set.seed(1)
  x <- rnorm(5000, 2, 0.5)
  iv <- ptbreg:::.hdr_intervals(x, 0.95)
  expect_equal(nrow(iv), 1)
  expect_equal(as.numeric(iv), 2 + c(-1, 1) * 1.96 * 0.5, tolerance = 0.03)
})

test_that("HDR of a bimodal sample has two pieces", {
  set.seed(2)
  x <- c(rnorm(2000, -3, 0.3), rnorm(2000, 3, 0.3))
  expect_equal(nrow(ptbreg:::.hdr_intervals(x, 0.9)), 2)
})

test_that("the four HDR cases follow Section 2 of the paper", {
  set.seed(3)
  mk <- function(p0, B = 2000) {
    nz <- round(B * (1 - p0))
    c(rep(0, B - nz), rnorm(nz, 1, 0.2))
  }
  alpha <- 0.05
  p_low <- 0.2
  p_high <- 0.8
  # Case 1: P0 >= p_high -> {0}
  r1 <- ptbreg:::.hdr_region(mk(0.85), alpha, p_low, p_high)
  expect_equal(r1$case, 1L)
  expect_true(r1$zero)
  expect_equal(nrow(r1$intervals), 0)
  # Case 2: p_low <= P0 < p_high -> HDR at (1 - alpha - P0)/(1 - P0), plus {0}
  b2 <- mk(0.5)
  r2 <- ptbreg:::.hdr_region(b2, alpha, p_low, p_high)
  expect_equal(r2$case, 2L)
  expect_true(r2$zero)
  nz2 <- b2[b2 != 0]
  cover2 <- mean(nz2 >= r2$intervals[1, 1] & nz2 <= r2$intervals[1, 2])
  expect_equal(cover2, (1 - alpha - 0.5) / 0.5, tolerance = 0.03)
  # Case 3: alpha <= P0 < p_low -> inflated HDR, plus {0}
  b3 <- mk(0.1)
  r3 <- ptbreg:::.hdr_region(b3, alpha, p_low, p_high)
  expect_equal(r3$case, 3L)
  expect_true(r3$zero)
  nz3 <- b3[b3 != 0]
  cover3 <- mean(nz3 >= r3$intervals[1, 1] & nz3 <= r3$intervals[1, 2])
  expect_equal(cover3, 1 - alpha + alpha * (0.1 + p_low), tolerance = 0.01)
  # Case 4: P0 < alpha -> 1 - alpha HDR only
  r4 <- ptbreg:::.hdr_region(mk(0.01), alpha, p_low, p_high)
  expect_equal(r4$case, 4L)
  expect_false(r4$zero)
  # Case 4 takes precedence when p_low < alpha
  expect_equal(ptbreg:::.hdr_region(mk(0.03), alpha, 0.01, p_high)$case, 4L)
})

test_that("degenerate draws do not break the HDR", {
  expect_equal(ptbreg:::.hdr_intervals(c(1, 1, 1, 1), 0.95), matrix(c(1, 1), 1))
  expect_equal(ptbreg:::.hdr_intervals(c(1, 2), 0.95), matrix(c(1, 2), 1))
  r <- ptbreg:::.hdr_region(rep(0, 10), 0.05, 0.2, 0.8)
  expect_true(r$zero)
})
