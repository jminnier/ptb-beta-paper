# Adaptive lasso fit with BIC tuning (Minnier, Tian & Cai 2011, Sec. 2 and Appendix A.4).
#
# Scale of the tuning parameter
# -----------------------------
# Throughout the package, lambda is defined on the scale of the objective
#
#     (1/2) sum_i w_i (y_i - alpha - x_i' beta)^2  +  lambda * sum_j |beta_j| / |beta_init_j|     (*)
#
# with case weights w_i (w_i = 1 for the original fit, w_i = G_i for a
# perturbed fit). This is the scale used by the BIC in Appendix A.4, by the
# Hessian-type matrices in Appendices A.3-A.4, and by the thresholds in
# Appendix A.2, where n * lambda_n = lambda (see `p0_thresholds()`). It is also
# the scale reported by the lars package, so lambda is directly comparable
# with the value (0.56) reported for the HIV example in the paper.
#
# glmnet minimizes  (1 / (2 * sum(w))) * sum_i w_i r_i^2 + lambda_glmnet * sum_j |b_j|
# (glmnet rescales the weights to sum to n, which is the same thing). We fit the
# adaptive lasso as a plain lasso on the rescaled design x_j * |beta_init_j|,
# so that b_j = beta_j / |beta_init_j| and the penalty is sum_j |b_j|.
# Multiplying the glmnet objective by sum(w) gives (*), hence
#
#     lambda = sum(w) * lambda_glmnet.
#
# `.lambda_to_glmnet()` / `.lambda_from_glmnet()` implement this conversion
# and are tested against lars in tests/testthat/test-alasso_fit.R.

#' Fit an adaptive lasso linear regression with BIC-selected tuning parameter
#'
#' Fits the adaptive lasso (ALASSO) estimator of Zou (2006) for a linear
#' regression model, with an unpenalized intercept, using the initial estimate
#' \eqn{\tilde\beta}{beta_init} (ordinary least squares by default) to build the
#' adaptive weights \eqn{1/|\tilde\beta_j|}{1/|beta_init_j|}. The tuning
#' parameter \eqn{\lambda}{lambda} is chosen on a grid by minimizing the
#' least-squares-approximation BIC of Appendix A.4 of Minnier, Tian and Cai
#' (2011).
#'
#' This is the building block of [ptb_alasso()]: the same function is called
#' once on the original data and once for every perturbation, with
#' `weights` set to the perturbation weights \eqn{G_i}. Both the initial
#' estimate and \eqn{\lambda}{lambda} are recomputed from the weighted data,
#' as in equations (3)-(4) of the paper.
#'
#' @section Objective function and scale of lambda:
#' The estimator minimizes
#' \deqn{\frac{1}{2}\sum_{i=1}^n w_i (y_i - \alpha - x_i^T\beta)^2 +
#'   \lambda \sum_{j=1}^p \frac{|\beta_j|}{|\tilde\beta_j|}}{
#'   (1/2) sum_i w_i (y_i - alpha - x_i'beta)^2 + lambda sum_j |beta_j|/|beta_init_j|}
#' over \eqn{(\alpha, \beta)}{(alpha, beta)}. This is the scale on which the BIC
#' of Appendix A.4 and the thresholds of Appendix A.2 are written (the paper's
#' \eqn{n\lambda_n}{n lambda_n} in Appendix A.2 equals `lambda` here), and it is
#' the scale reported by the \pkg{lars} package. Internally the model is fitted
#' with [glmnet::glmnet()] on the rescaled design \eqn{x_j|\tilde\beta_j|}{x_j |beta_init_j|}
#' with `standardize = FALSE`; the glmnet tuning parameter equals
#' `lambda / sum(weights)`.
#'
#' @section BIC:
#' For each \eqn{\lambda}{lambda} on the grid,
#' \deqn{\mathrm{BIC}(\lambda) = \hat\sigma^{-2}(\hat\beta(\lambda)-\tilde\beta)^T
#'   \{X^TWX + \lambda\,\mathrm{diag}(I(\hat\beta_j(\lambda)\ne 0)/|\tilde\beta_j\hat\beta_j(\lambda)|)\}
#'   (\hat\beta(\lambda)-\tilde\beta) + \hat q_\lambda\,\omega_n,}{
#'   BIC(lambda) = (b(lambda) - beta_init)' {X'WX + lambda diag(I(b_j != 0)/|beta_init_j b_j|)} (b(lambda) - beta_init) / sigma2
#'   + q(lambda) * omega_n,}
#' where \eqn{X}{X} is the (weighted) centered design, \eqn{\hat\sigma^2}{sigma2}
#' is the residual variance from the initial fit, \eqn{\hat q_\lambda}{q(lambda)}
#' is the number of nonzero coefficients and
#' \eqn{\omega_n = \min(n^{0.1}, \log n)}{omega_n = min(n^0.1, log n)} (`omega = "min"`, the
#' paper's choice) or \eqn{\log n}{log n} (`omega = "logn"`). This is the
#' paper's display in Appendix A.4 with the quadratic form written for the
#' covariance of \eqn{\hat\beta}{beta-hat} rather than of
#' \eqn{n^{1/2}\hat\beta}{sqrt(n) beta-hat}, so that the quadratic term and the
#' penalty \eqn{\hat q_\lambda\omega_n}{q(lambda) omega_n} are on the same scale, as in
#' Wang and Leng (2007).
#'
#' @param x Numeric matrix of predictors (n rows, p columns), without an
#'   intercept column. Columns are used on their original scale (no
#'   standardization), as in the paper.
#' @param y Numeric response vector of length n.
#' @param weights Optional nonnegative case weights of length n. `NULL`
#'   (default) means all weights equal 1. [ptb_alasso()] passes the
#'   perturbation weights \eqn{G_i}{G_i} here.
#' @param family Model family. Only `"gaussian"` (least-squares linear
#'   regression, the setting of the paper) is currently implemented; the
#'   argument exists so that generalized linear models can be added without
#'   changing the interface.
#' @param init Initial estimator used for the adaptive weights: `"ols"`
#'   (default; requires n > p + 1) or `"ridge"`, a ridge regression estimate
#'   that the paper suggests when p is large relative to n.
#' @param ridge_lambda Ridge penalty used when `init = "ridge"`, on the scale
#'   of \eqn{\frac12\sum w_i r_i^2 + \frac{\kappa}{2}\|\beta\|^2}{(1/2) sum w r^2 + (kappa/2)||beta||^2}.
#'   Defaults to `1e-3 * sum(weights)`.
#' @param omega Penalty per degree of freedom in the BIC: `"min"` for
#'   \eqn{\min(n^{0.1}, \log n)}{min(n^0.1, log n)} (default, as in the paper) or `"logn"`.
#' @param nlambda Number of values on the log-spaced \eqn{\lambda}{lambda} grid.
#' @param lambda_min_ratio Smallest \eqn{\lambda}{lambda} on the grid as a fraction of
#'   the smallest value that sets every coefficient to zero.
#' @param thresh Convergence threshold passed to [glmnet::glmnet()]. The
#'   default is much smaller than glmnet's so the solutions match the exact
#'   lasso path closely.
#' @param keep_path If `TRUE`, also return the grid, BIC values and the
#'   coefficient path.
#'
#' @return An object of class `"alasso_fit"`, a list with components
#' \describe{
#'   \item{`intercept`}{Estimated intercept \eqn{\hat\alpha}{alpha-hat}.}
#'   \item{`beta`}{Named vector of ALASSO estimates \eqn{\hat\beta}{beta-hat}.}
#'   \item{`beta_init`}{Initial (OLS or ridge) estimates \eqn{\tilde\beta}{beta-tilde}.}
#'   \item{`intercept_init`}{Intercept of the initial fit.}
#'   \item{`lambda`}{Selected \eqn{\lambda}{lambda}, on the scale described above.}
#'   \item{`sigma2`}{Residual variance \eqn{\hat\sigma^2}{sigma2-hat} from the initial fit.}
#'   \item{`df`}{Number of nonzero coefficients.}
#'   \item{`xtx`}{\eqn{X^TWX}{X'WX} for the weighted-centered design.}
#'   \item{`n`, `sum_w`}{Number of observations and sum of the weights.}
#'   \item{`omega_n`}{BIC penalty per degree of freedom.}
#'   \item{`path`}{If `keep_path = TRUE`, a list with `lambda`, `bic` and the
#'     p x nlambda coefficient matrix `beta`.}
#' }
#'
#' @references
#' Minnier, J., Tian, L. and Cai, T. (2011). A perturbation method for
#' inference on regularized regression estimates. *Journal of the American
#' Statistical Association*, 106(496), 1371-1382.
#' \doi{10.1198/jasa.2011.tm10382}
#'
#' Zou, H. (2006). The adaptive lasso and its oracle properties. *Journal of
#' the American Statistical Association*, 101(476), 1418-1429.
#'
#' Wang, H. and Leng, C. (2007). Unified LASSO estimation by least squares
#' approximation. *Journal of the American Statistical Association*, 102(479),
#' 1039-1048.
#'
#' @seealso [ptb_alasso()] for perturbation inference built on this fit.
#'
#' @examples
#' set.seed(1)
#' dat <- simulate_lm_data(n = 200, beta = c(1, 1, 0.5, 0.5, rep(0, 6)))
#' fit <- alasso_fit(dat$x, dat$y)
#' fit
#' coef(fit)
#'
#' # The same fit with case weights, as used for one perturbation
#' g <- rexp(200)
#' coef(alasso_fit(dat$x, dat$y, weights = g))
#' @export
alasso_fit <- function(x, y, weights = NULL, family = "gaussian",
                       init = c("ols", "ridge"), ridge_lambda = NULL,
                       omega = c("min", "logn"), nlambda = 500,
                       lambda_min_ratio = 1e-4, thresh = 1e-14,
                       keep_path = FALSE) {
  init <- match.arg(init)
  omega <- match.arg(omega)
  .check_family(family)
  xy <- .check_xy(x, y)
  x <- xy$x
  y <- xy$y
  n <- nrow(x)
  p <- ncol(x)
  w <- .check_weights(weights, n)
  sum_w <- sum(w)

  # ---- Weighted centering --------------------------------------------------
  # The intercept is unpenalized, so it can be profiled out by centering x and
  # y at their weighted means. For a perturbed fit this is the "weighted
  # centering" of the perturbed objective (3).
  mx <- colSums(x * w) / sum_w
  my <- sum(y * w) / sum_w
  xc <- sweep(x, 2, mx)
  yc <- y - my
  xtx <- crossprod(xc * sqrt(w))        # X'WX (centered)
  xty <- crossprod(xc, w * yc)          # X'Wy (centered)

  # ---- Initial estimator beta_init (minimizer of eq. 3) --------------------
  ini <- .init_estimate(xtx, xty, xc, yc, w, n, p, init, ridge_lambda)
  beta_init <- ini$beta
  sigma2 <- ini$sigma2

  # ---- Adaptive lasso path via glmnet --------------------------------------
  # Rescale column j by |beta_init_j| so the adaptive lasso becomes a lasso.
  scale_j <- abs(beta_init)
  xs <- sweep(xc, 2, scale_j, `*`)
  # Smallest lambda (scale (*)) at which all coefficients are zero.
  lambda_max <- max(abs(crossprod(xs, w * yc)))
  if (!is.finite(lambda_max) || lambda_max <= 0) {
    stop("Cannot fit the adaptive lasso: the response is constant or ",
         "uncorrelated with every predictor after centering.", call. = FALSE)
  }
  lambda_grid <- exp(seq(log(lambda_max), log(lambda_max * lambda_min_ratio),
                         length.out = nlambda))
  gfit <- .glmnet_fit(xs, yc, w, .lambda_to_glmnet(lambda_grid, sum_w),
                      thresh = thresh, maxit = 1e6)
  # Back-transform to the original coefficient scale: beta_j = b_j * |beta_init_j|.
  bpath <- as.matrix(gfit$beta) * scale_j
  lambda_grid <- .lambda_from_glmnet(gfit$lambda, sum_w)

  # ---- BIC (Appendix A.4) and choice of lambda ------------------------------
  omega_n <- .omega_n(n, omega)
  bic <- .alasso_bic(bpath, beta_init, lambda_grid, xtx, sigma2, omega_n)
  k <- which.min(bic)
  beta <- bpath[, k]
  names(beta) <- colnames(x)
  names(beta_init) <- colnames(x)

  out <- list(
    intercept = my - sum(mx * beta),
    beta = beta,
    beta_init = beta_init,
    intercept_init = my - sum(mx * beta_init),
    lambda = lambda_grid[k],
    sigma2 = sigma2,
    df = sum(beta != 0),
    xtx = xtx,
    n = n,
    sum_w = sum_w,
    omega_n = omega_n,
    init = init,
    family = family
  )
  if (keep_path) {
    rownames(bpath) <- colnames(x)
    out$path <- list(lambda = lambda_grid, bic = bic, beta = bpath)
  }
  class(out) <- "alasso_fit"
  out
}

# Lasso path for the rescaled design, without intercept or standardization.
# glmnet >= 5.0 takes the convergence settings through `control = list(...)`
# and warns when `thresh` / `maxit` are passed directly; glmnet 4.x has no
# `control` argument. Pass them whichever way the installed version expects.
.glmnet_fit <- function(x, y, w, lambda, thresh, maxit) {
  args <- list(x = x, y = y, family = "gaussian", weights = w, alpha = 1,
               lambda = lambda, standardize = FALSE, intercept = FALSE)
  if ("control" %in% names(formals(glmnet::glmnet))) {
    args$control <- list(thresh = thresh, maxit = maxit)
  } else {
    args$thresh <- thresh
    args$maxit <- maxit
  }
  do.call(glmnet::glmnet, args)
}

# Convert lambda on scale (*) to glmnet's scale and back (see header comment).
.lambda_to_glmnet <- function(lambda, sum_w) lambda / sum_w
.lambda_from_glmnet <- function(lambda_glmnet, sum_w) lambda_glmnet * sum_w

# BIC penalty per degree of freedom (Appendix A.4).
.omega_n <- function(n, omega = c("min", "logn")) {
  omega <- match.arg(omega)
  if (omega == "min") min(n^0.1, log(n)) else log(n)
}

# Initial estimate beta_init minimizing the (weighted) least-squares objective (3),
# and the residual variance sigma2 used in the BIC and the thresholds.
#   xtx, xty : X'WX and X'Wy for the weighted-centered data
.init_estimate <- function(xtx, xty, xc, yc, w, n, p, init, ridge_lambda) {
  if (init == "ols") {
    if (n <= p + 1) {
      stop("init = \"ols\" needs more observations than predictors + 1 ",
           "(n = ", n, ", p = ", p, "). Use init = \"ridge\".", call. = FALSE)
    }
    ch <- tryCatch(chol(xtx), error = function(e) NULL)
    if (is.null(ch)) {
      stop("X'X is singular, so the OLS initial estimate is not defined ",
           "(collinear or constant columns?). Remove them or use ",
           "init = \"ridge\".", call. = FALSE)
    }
    beta <- drop(backsolve(ch, forwardsolve(t(ch), xty)))
    df_resid <- n - p - 1
  } else {
    kappa <- if (is.null(ridge_lambda)) 1e-3 * sum(w) else ridge_lambda
    if (!is.numeric(kappa) || length(kappa) != 1 || kappa <= 0) {
      stop("`ridge_lambda` must be a single positive number.", call. = FALSE)
    }
    a_inv <- solve(xtx + diag(kappa, p))
    beta <- drop(a_inv %*% xty)
    # Effective degrees of freedom of the ridge fit: trace of the hat matrix.
    df_resid <- n - sum(diag(a_inv %*% xtx)) - 1
    if (df_resid <= 0) {
      stop("Too few residual degrees of freedom to estimate sigma^2; ",
           "increase `ridge_lambda`.", call. = FALSE)
    }
  }
  resid <- yc - drop(xc %*% beta)
  # sum(w) is about n for perturbation weights with mean 1, so this reduces to
  # RSS / (n - p - 1) when all weights are 1.
  sigma2 <- sum(w * resid^2) * (n / sum(w)) / df_resid
  if (any(beta == 0)) {
    warning("Some initial estimates are exactly 0; the corresponding ",
            "coefficients are fixed at 0.", call. = FALSE)
  }
  list(beta = beta, sigma2 = sigma2)
}

# BIC(lambda) of Appendix A.4 for every column of the p x L coefficient matrix
# `bpath`. Vectorized over the grid.
.alasso_bic <- function(bpath, beta_init, lambda, xtx, sigma2, omega_n) {
  d <- bpath - beta_init                       # beta(lambda) - beta_init
  quad <- colSums(d * (xtx %*% d))             # d' X'WX d
  nz <- bpath != 0
  # lambda * sum_j I(b_j != 0) d_j^2 / |beta_init_j b_j|
  pen_mat <- ifelse(nz, d^2 / abs(beta_init * bpath), 0)
  pen_mat[!is.finite(pen_mat)] <- 0
  quad <- quad + lambda * colSums(pen_mat)
  quad / sigma2 + colSums(nz) * omega_n
}

#' @export
print.alasso_fit <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("Adaptive lasso fit (", x$family, ", ", x$init, " initial estimate)\n",
      sep = "")
  cat("  n =", x$n, " p =", length(x$beta), " nonzero =", x$df, "\n")
  cat("  lambda (BIC) =", format(x$lambda, digits = digits),
      "  sigma^2 =", format(x$sigma2, digits = digits), "\n\n")
  print(round(cbind(estimate = x$beta, initial = x$beta_init), digits))
  invisible(x)
}

#' @export
coef.alasso_fit <- function(object, ...) {
  c("(Intercept)" = object$intercept, object$beta)
}
