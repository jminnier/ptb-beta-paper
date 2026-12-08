test_that("p0_thresholds follows the formulas of Appendix A.2", {
  th <- p0_thresholds(lambda = 2, sigma2 = 1.5, level = 0.95)
  expect_equal(th$p_low, min(sqrt(2 / pi) * exp(-2 / 6), 0.49))
  expect_equal(th$p_high_star, 1 - sqrt(2 / pi) * exp(-2 / 1.5))
  expect_equal(th$p_high, min(th$p_high_star, 0.95))
  # large lambda: p_high capped at the level, p_low small
  th2 <- p0_thresholds(lambda = 50, sigma2 = 1, level = 0.9)
  expect_equal(th2$p_high, 0.9)
  expect_lt(th2$p_low, 1e-5)
  # no 0.5 floor on p_high (the 2016 code had one; the paper does not)
  expect_lt(p0_thresholds(0.01, 1)$p_high_star, 0.5)
  expect_false("p_high" %in% names(p0_thresholds(1, 1)))
  expect_error(p0_thresholds(1, 1, level = 2), "level")
})
