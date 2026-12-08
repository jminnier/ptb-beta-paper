#' Sandwich standard errors for the adaptive lasso
#'
#' Computes the local quadratic approximation (LQA) sandwich standard errors
#' of Fan and Li (2001) and Zou (2006), equation (2) of Minnier, Tian and Cai
#' (2011). These are the comparison standard errors behind the `"asym"`
#' regions of [confint.ptbreg()]. They are zero for coefficients estimated as
#' zero, which is the shortcoming the perturbation method addresses.
#'
#' For the least-squares objective of [alasso_fit()] and the active set
#' \eqn{\hat A = \{j: \hat\beta_j \ne 0\}}{A = {j : beta-hat_j != 0}},
#' \deqn{\widehat{\mathrm{cov}}(\hat\beta_{\hat A}) = \hat\sigma^2 (X_{\hat A}^TX_{\hat A} + \Sigma_\lambda)^{-1}
#'   X_{\hat A}^TX_{\hat A} (X_{\hat A}^TX_{\hat A} + \Sigma_\lambda)^{-1},}{
#'   cov(beta-hat_A) = sigma2 (X_A'X_A + S)^-1 X_A'X_A (X_A'X_A + S)^-1,}
#' with \eqn{\Sigma_\lambda = \lambda\,\mathrm{diag}\{1/|\tilde\beta_j\hat\beta_j|\}_{j\in\hat A}}{S = lambda diag(1/|beta-tilde_j beta-hat_j|)}
#' and \eqn{X}{X} the centered design.
#'
#' @param object A `"ptbreg"` object from [ptb_alasso()] or an
#'   `"alasso_fit"` object from [alasso_fit()].
#' @param sigma2 Error variance to plug in. Defaults to the residual variance
#'   of the unregularized fit, as in the paper's data example; the paper's
#'   simulations used the true value.
#'
#' @return Named vector of standard errors (0 where \eqn{\hat\beta_j = 0}{beta-hat_j = 0}).
#'
#' @references
#' Fan, J. and Li, R. (2001). Variable selection via nonconcave penalized
#' likelihood and its oracle properties. *Journal of the American Statistical
#' Association*, 96(456), 1348-1360.
#'
#' Zou, H. (2006). The adaptive lasso and its oracle properties. *Journal of
#' the American Statistical Association*, 101(476), 1418-1429.
#'
#' @examples
#' set.seed(1)
#' dat <- simulate_lm_data(n = 200, beta = c(1, 1, 0.5, 0.5, rep(0, 6)))
#' asym_se(alasso_fit(dat$x, dat$y))
#' @export
asym_se <- function(object, sigma2 = NULL) {
  fit <- if (inherits(object, "ptbreg")) object$fit else object
  if (!inherits(fit, "alasso_fit")) {
    stop("`object` must come from ptb_alasso() or alasso_fit().", call. = FALSE)
  }
  if (is.null(sigma2)) sigma2 <- fit$sigma2
  beta <- fit$beta
  se <- stats::setNames(rep(0, length(beta)), names(beta))
  a <- which(beta != 0)
  if (length(a) == 0) return(se)
  xtx_a <- fit$xtx[a, a, drop = FALSE]
  s_lam <- diag(fit$lambda / abs(fit$beta_init[a] * beta[a]), length(a))
  m <- solve(xtx_a + s_lam)
  se[a] <- sqrt(diag(sigma2 * m %*% xtx_a %*% m))
  se
}
