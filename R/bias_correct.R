#' Bias-corrected adaptive lasso estimates
#'
#' Estimates the finite-sample shrinkage bias of each nonzero adaptive lasso
#' coefficient from the perturbation draws and returns bias-corrected
#' estimates (Minnier, Tian and Cai 2011, Appendix A.3).
#'
#' The corrected estimate is
#' \eqn{\hat\beta^{BC}_j = \hat\beta_j + I(\hat\beta_j \ne 0)\,\widehat{\mathrm{bias}}_j}{beta-hat^BC_j = beta-hat_j + I(beta-hat_j != 0) bias_j}, with
#' \deqn{\widehat{\mathrm{bias}}_j = \bar\lambda^*\, s_j\,
#'   \frac{(\hat A_\lambda^{-1})_{jj}}{n\max(|\hat\xi_{7.5,j}|, |\hat\xi_{97.5,j}|)},}{
#'   bias_j = mean(lambda*) s_j (A_lambda^-1)_jj / (n max(|xi_7.5,j|, |xi_97.5,j|)),}
#' where
#' \itemize{
#'   \item \eqn{\bar\lambda^*}{mean(lambda*)} is the mean of the perturbed tuning parameters;
#'   \item \eqn{s_j = -1}{s_j = -1} if more perturbed estimates
#'     \eqn{\hat\beta^*_j}{beta-hat*_j} are negative than positive and \eqn{+1}{+1} otherwise;
#'   \item \eqn{\hat A_\lambda = n^{-1}\{X_{\hat A}^TX_{\hat A} + \lambda\,\mathrm{diag}(1/\tilde\beta_j^2)\}}{A_lambda = n^-1 (X_A'X_A + lambda diag(1/beta-tilde_j^2))}
#'     on the active set \eqn{\hat A}{A} (Cai, Huang and Tian 2009);
#'   \item \eqn{\hat\xi_{r,j}}{xi_r,j} is the \eqn{r}{r}th percentile of the perturbed
#'     initial estimates \eqn{\tilde\beta^*_j}{beta-tilde*_j}, so the denominator is a stabilized
#'     \eqn{|\tilde\beta_j|}{|beta-tilde_j|}.
#' }
#' This is the first-order bias of the adaptive lasso,
#' \eqn{-\lambda (X^TX)^{-1}\mathrm{sign}(\beta)/|\tilde\beta|}{-lambda (X'X)^-1 sign(beta)/|beta-tilde|},
#' estimated from the perturbation draws. The paper prints the leading factor
#' as the mean of \eqn{\hat\beta^*_j}{beta-hat*_j}; the authors' code uses the mean of
#' \eqn{\lambda^*}{lambda*}, which is the factor that gives the expression the units of a
#' coefficient, and that is what is implemented here.
#'
#' @param object A `"ptbreg"` object from [ptb_alasso()].
#'
#' @return A data frame with columns `term`, `estimate`
#'   (\eqn{\hat\beta_j}{beta-hat_j}), `bias` (0 for coefficients estimated as zero) and
#'   `estimate_bc`.
#'
#' @references
#' Minnier, J., Tian, L. and Cai, T. (2011). A perturbation method for
#' inference on regularized regression estimates. *Journal of the American
#' Statistical Association*, 106(496), 1371-1382.
#' \doi{10.1198/jasa.2011.tm10382}
#'
#' Cai, T., Huang, J. and Tian, L. (2009). Regularized estimation for the
#' accelerated failure time model. *Biometrics*, 65(2), 394-404.
#'
#' @examples
#' set.seed(1)
#' dat <- simulate_lm_data(n = 200, beta = c(1, 1, 0.5, 0.5, rep(0, 6)), sigma = 2)
#' pf <- ptb_alasso(dat$x, dat$y, B = 100)
#' bias_correct(pf)
#' @export
bias_correct <- function(object) {
  if (!inherits(object, "ptbreg")) {
    stop("`object` must be a \"ptbreg\" object from ptb_alasso().", call. = FALSE)
  }
  fit <- object$fit
  beta <- object$coefficients
  n <- object$n
  bias <- stats::setNames(rep(0, length(beta)), names(beta))
  a <- which(beta != 0)
  if (length(a) > 0) {
    # A_lambda on the active set (Appendix A.3).
    a_lam <- (fit$xtx[a, a, drop = FALSE] +
                diag(fit$lambda / fit$beta_init[a]^2, length(a))) / n
    a_inv_jj <- diag(solve(a_lam))
    # Direction: sign of the majority of the perturbed estimates.
    d <- object$draws[, a, drop = FALSE]
    s <- ifelse(colSums((d > 0) - (d < 0)) < 0, -1, 1)
    # Stabilized |beta_init_j| from the 7.5th and 97.5th percentiles of beta_init*.
    xi <- apply(object$draws_init[, a, drop = FALSE], 2, stats::quantile,
                probs = c(0.075, 0.975), names = FALSE)
    denom <- n * pmax(abs(xi[1, ]), abs(xi[2, ]))
    bias[a] <- mean(object$draws_lambda) * s * a_inv_jj / denom
  }
  data.frame(term = names(beta), estimate = unname(beta), bias = unname(bias),
             estimate_bc = unname(beta + bias), stringsAsFactors = FALSE)
}
