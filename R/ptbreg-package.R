#' ptbreg: Perturbation Inference for Regularized Regression Estimates
#'
#' Implements the perturbation resampling method of Minnier, Tian and Cai
#' (2011) for inference on adaptive lasso (ALASSO) estimates in linear
#' regression.
#'
#' Regularized estimators such as the adaptive lasso set some coefficients
#' exactly to zero, so their sampling distributions have a point mass at zero
#' and standard errors from the usual sandwich formula are zero for those
#' coefficients. The perturbation method reweights the data with i.i.d.
#' positive weights, refits both the initial and the regularized estimators
#' (re-tuning \eqn{\lambda}{lambda} by BIC each time), and uses the resulting draws to
#' build confidence regions that can include the point zero.
#'
#' @section Main functions:
#' \describe{
#'   \item{[ptb_alasso()]}{Fit the adaptive lasso and draw perturbation samples.}
#'   \item{[confint.ptbreg()]}{Marginal regions: highest density (HDR), normal,
#'     quantile, and the OLS and sandwich comparisons.}
#'   \item{[simultaneous_cr()]}{Simultaneous regions: Sim, SimHDR, SimOLS.}
#'   \item{[bias_correct()]}{Bias-corrected estimates.}
#'   \item{[alasso_fit()]}{A single adaptive lasso fit with BIC tuning.}
#'   \item{[plot.ptbreg()], [summary.ptbreg()]}{Display results.}
#' }
#'
#' @references
#' Minnier, J., Tian, L. and Cai, T. (2011). A perturbation method for
#' inference on regularized regression estimates. *Journal of the American
#' Statistical Association*, 106(496), 1371-1382.
#' \doi{10.1198/jasa.2011.tm10382}
#'
#' @keywords internal
"_PACKAGE"
