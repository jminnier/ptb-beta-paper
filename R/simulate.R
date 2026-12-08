#' Simulate data from the linear model used in the paper's simulations
#'
#' Generates \eqn{y = \alpha + X\beta + \epsilon}{y = alpha + X beta + epsilon}
#' with standard normal predictors that have a common pairwise correlation
#' \eqn{\rho}{rho} and \eqn{\epsilon \sim N(0, \sigma^2)}{epsilon ~ N(0, sigma^2)}, the
#' design of Section 3 of Minnier, Tian and Cai (2011).
#'
#' The predictors are built as \eqn{x_{ij} = \sqrt{1-\rho}\,z_{ij} + \sqrt{\rho}\,z_{i0}}{x_ij = sqrt(1 - rho) z_ij + sqrt(rho) z_i0}
#' with independent standard normal \eqn{z}{z}, so each has variance 1 and
#' every pair has correlation \eqn{\rho}{rho}.
#'
#' @param n Sample size.
#' @param beta Vector of true coefficients; its length sets p. The paper uses
#'   `c(1, 1, 0.5, 0.5, rep(0, p - 4))` with p = 10 or 20.
#' @param rho Common pairwise correlation of the predictors, in \[0, 1).
#' @param sigma Error standard deviation.
#' @param intercept True intercept.
#'
#' @return A list with the n x p matrix `x`, the response `y`, and the true
#'   `beta`, `rho` and `sigma`.
#'
#' @examples
#' set.seed(1)
#' dat <- simulate_lm_data(100, beta = c(1, 1, 0.5, 0.5, rep(0, 6)), rho = 0.5)
#' round(cor(dat$x)[1:3, 1:3], 2)
#' @export
simulate_lm_data <- function(n, beta, rho = 0, sigma = 1, intercept = 0) {
  if (!is.numeric(rho) || length(rho) != 1 || rho < 0 || rho >= 1) {
    stop("`rho` must be a single number in [0, 1).", call. = FALSE)
  }
  p <- length(beta)
  z0 <- stats::rnorm(n)
  x <- sqrt(1 - rho) * matrix(stats::rnorm(n * p), n, p) + sqrt(rho) * z0
  colnames(x) <- paste0("x", seq_len(p))
  y <- intercept + drop(x %*% beta) + stats::rnorm(n, sd = sigma)
  list(x = x, y = y, beta = beta, rho = rho, sigma = sigma)
}
