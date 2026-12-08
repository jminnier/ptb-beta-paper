#' Perturbation resampling for the adaptive lasso
#'
#' Fits the adaptive lasso (ALASSO) to the data and approximates its sampling
#' distribution with the perturbation method of Minnier, Tian and Cai (2011).
#' The returned object holds the perturbed estimates, from which
#' [confint.ptbreg()] and [simultaneous_cr()] build confidence regions.
#'
#' @section Algorithm:
#' For \eqn{m = 1, \dots, B}{m = 1, ..., B}:
#' \enumerate{
#'   \item Draw \eqn{G_1, \dots, G_n}{G_1, ..., G_n} i.i.d. from a positive distribution with
#'     mean 1 and variance 1 (by default the standard exponential).
#'   \item Minimize the perturbed least-squares objective
#'     \eqn{\tilde L^*(\theta) = n^{-1}\sum_i G_i (y_i - \alpha - x_i^T\beta)^2}{L*(theta) = n^-1 sum G_i (y_i - alpha - x_i'beta)^2}
#'     to get the perturbed initial estimate \eqn{\tilde\beta^*}{beta-tilde*} (equation 3).
#'   \item Minimize the perturbed regularized objective (equation 4), whose
#'     adaptive weights are \eqn{1/|\tilde\beta^*_j|}{1/|beta-tilde*_j|}, with
#'     \eqn{\lambda^*}{lambda*} re-selected by BIC on the perturbed objective, to get
#'     \eqn{\hat\beta^*_m}{beta-hat*_m}.
#' }
#' Both steps are carried out by [alasso_fit()] with `weights = G`. The
#' conditional distribution of \eqn{\hat\beta^* - \hat\beta}{beta-hat* - beta-hat} given the data
#' approximates the distribution of \eqn{\hat\beta - \beta_0}{beta-hat - beta_0}, including the
#' positive probability that a coefficient is estimated as exactly zero.
#'
#' The thresholds \eqn{\hat p_{low}}{p_low} and \eqn{\hat p^*_{high}}{p*_high} used by the
#' confidence regions are computed from the original fit with
#' [p0_thresholds()].
#'
#' @section Reproducibility and parallel computing:
#' With `parallel = FALSE` the perturbation weights are drawn sequentially
#' from R's random number generator, so `set.seed()` before the call makes the
#' result reproducible. With `parallel = TRUE` the perturbations are run with
#' [future.apply::future_lapply()] using parallel-safe L'Ecuyer-CMRG streams
#' (`future.seed = TRUE`); results are reproducible under `set.seed()` for any
#' [future::plan()], but differ from the sequential draws. Choose the
#' backend with `future::plan()`, e.g. `future::plan("multisession")`.
#'
#' @inheritParams alasso_fit
#' @param B Number of perturbation samples (\eqn{M}{M} in the paper). The
#'   paper uses 500.
#' @param weight_fun Function of `n` returning `n` positive perturbation
#'   weights with mean 1 and variance 1. Defaults to [stats::rexp()].
#' @param parallel Logical; run the perturbations in parallel with
#'   \pkg{future.apply} (must be installed).
#' @param progress Logical; print a dot every 10 perturbations.
#' @param ... Further arguments passed to [alasso_fit()], e.g. `nlambda`,
#'   `lambda_min_ratio`, `ridge_lambda`.
#'
#' @return An object of class `"ptbreg"`: a list with components
#' \describe{
#'   \item{`fit`}{The [alasso_fit()] object for the original data.}
#'   \item{`coefficients`}{ALASSO estimates \eqn{\hat\beta}{beta-hat} (named).}
#'   \item{`draws`}{B x p matrix of perturbed ALASSO estimates \eqn{\hat\beta^*}{beta-hat*}.}
#'   \item{`draws_init`}{B x p matrix of perturbed initial (OLS) estimates
#'     \eqn{\tilde\beta^*}{beta-tilde*}.}
#'   \item{`draws_intercept`}{Perturbed intercepts (length B).}
#'   \item{`draws_lambda`}{Perturbed tuning parameters \eqn{\lambda^*}{lambda*} (length B).}
#'   \item{`p0`}{\eqn{\hat P_{0j}}{P0_j}: proportion of draws with \eqn{\hat\beta^*_j = 0}{beta-hat*_j = 0}.}
#'   \item{`thresholds`}{List with `p_low` and `p_high_star`, from [p0_thresholds()].}
#'   \item{`n`, `B`, `call`, `failed`}{Sample size, number of successful
#'     perturbations, the call, and the number of perturbed fits that failed
#'     and were dropped.}
#' }
#'
#' @references
#' Minnier, J., Tian, L. and Cai, T. (2011). A perturbation method for
#' inference on regularized regression estimates. *Journal of the American
#' Statistical Association*, 106(496), 1371-1382.
#' \doi{10.1198/jasa.2011.tm10382}
#'
#' @seealso [confint.ptbreg()], [simultaneous_cr()], [bias_correct()],
#'   [asym_se()], [summary.ptbreg()], [plot.ptbreg()].
#'
#' @examples
#' set.seed(1)
#' dat <- simulate_lm_data(n = 200, beta = c(1, 1, 0.5, 0.5, rep(0, 6)))
#' pf <- ptb_alasso(dat$x, dat$y, B = 100)
#' pf
#' summary(pf)
#' confint(pf, type = "hdr")
#' @export
ptb_alasso <- function(x, y, family = "gaussian", B = 500,
                       init = c("ols", "ridge"), omega = c("min", "logn"),
                       weight_fun = stats::rexp, parallel = FALSE,
                       progress = FALSE, ...) {
  cl <- match.call()
  init <- match.arg(init)
  omega <- match.arg(omega)
  .check_family(family)
  if (!is.numeric(B) || length(B) != 1 || B < 2) {
    stop("`B` must be a single number of at least 2.", call. = FALSE)
  }
  B <- as.integer(B)
  xy <- .check_xy(x, y)
  x <- xy$x
  y <- xy$y
  n <- nrow(x)

  # ---- Fit to the original data ---------------------------------------------
  fit <- alasso_fit(x, y, family = family, init = init, omega = omega, ...)

  # ---- One perturbation: eqs. (3)-(4) with weights G ------------------------
  one_draw <- function(m) {
    g <- weight_fun(n)
    if (length(g) != n || any(!is.finite(g)) || any(g <= 0)) {
      stop("`weight_fun(n)` must return n positive, finite numbers.",
           call. = FALSE)
    }
    f <- tryCatch(
      suppressWarnings(alasso_fit(x, y, weights = g, family = family,
                                  init = init, omega = omega, ...)),
      error = function(e) NULL
    )
    if (progress && m %% 10 == 0) cat(".")
    if (is.null(f)) return(NULL)
    list(beta = f$beta, beta_init = f$beta_init, intercept = f$intercept,
         lambda = f$lambda)
  }

  if (parallel) {
    if (!requireNamespace("future.apply", quietly = TRUE)) {
      stop("parallel = TRUE needs the future.apply package.", call. = FALSE)
    }
    res <- future.apply::future_lapply(seq_len(B), one_draw,
                                       future.seed = TRUE)
  } else {
    res <- lapply(seq_len(B), one_draw)
  }
  if (progress) cat("\n")

  ok <- !vapply(res, is.null, logical(1))
  failed <- sum(!ok)
  if (failed > 0) {
    warning(failed, " of ", B, " perturbed fits failed and were dropped.",
            call. = FALSE)
  }
  res <- res[ok]
  if (length(res) < 2) stop("Fewer than 2 perturbed fits succeeded.", call. = FALSE)

  draws <- do.call(rbind, lapply(res, `[[`, "beta"))
  draws_init <- do.call(rbind, lapply(res, `[[`, "beta_init"))
  colnames(draws) <- colnames(draws_init) <- colnames(x)

  # ---- Summaries used by every confidence region ----------------------------
  p0 <- colMeans(draws == 0)                                 # P0_j-hat
  thr <- p0_thresholds(fit$lambda, fit$sigma2)               # Appendix A.2

  out <- list(
    fit = fit,
    coefficients = fit$beta,
    draws = draws,
    draws_init = draws_init,
    draws_intercept = vapply(res, `[[`, numeric(1), "intercept"),
    draws_lambda = vapply(res, `[[`, numeric(1), "lambda"),
    p0 = p0,
    thresholds = thr,
    n = n,
    B = nrow(draws),
    failed = failed,
    call = cl
  )
  class(out) <- "ptbreg"
  out
}

#' Thresholds for the proportion of perturbed zeros
#'
#' Computes the thresholds \eqn{\hat p_{low}}{p_low} and \eqn{\hat p_{high}}{p_high}
#' that the confidence regions compare with \eqn{\hat P_{0j}}{P0_j}, the
#' proportion of perturbed estimates equal to zero (Minnier, Tian and Cai 2011,
#' Section 3 and Appendix A.2):
#' \deqn{\hat p_{low} = \min\{\sqrt{2/\pi}\exp(-n\lambda_n/(4\hat\sigma^2)), 0.49\},}{
#'   p_low = min{ sqrt(2/pi) exp(-n lambda_n / (4 sigma2)), 0.49 },}
#' \deqn{\hat p_{high} = \min\{1 - \sqrt{2/\pi}\exp(-n\lambda_n/\hat\sigma^2), 1-\alpha\}.}{
#'   p_high = min{ 1 - sqrt(2/pi) exp(-n lambda_n / sigma2), 1 - alpha }.}
#' In the paper's univariate derivation (Appendix A.2) a coefficient is set
#' to zero when its squared initial estimate is below \eqn{\lambda_n}{lambda_n},
#' which corresponds to \eqn{n\lambda_n = \lambda}{n lambda_n = lambda} on the scale of
#' [alasso_fit()]. So `lambda` here is the value returned by [alasso_fit()].
#'
#' @param lambda Selected tuning parameter, on the scale of [alasso_fit()].
#' @param sigma2 Residual variance estimate \eqn{\hat\sigma^2}{sigma2-hat}.
#' @param level Optional confidence level \eqn{1-\alpha}{1 - alpha}. If given,
#'   `p_high` is also returned, capped at `level`.
#'
#' @return A list with `p_low`, `p_high_star` (the uncapped
#'   \eqn{1-\sqrt{2/\pi}\exp(-\lambda/\hat\sigma^2)}{1 - sqrt(2/pi) exp(-lambda/sigma2)}) and, if
#'   `level` is given, `p_high = min(p_high_star, level)`.
#'
#' @examples
#' p0_thresholds(lambda = 0.56, sigma2 = 0.3, level = 0.95)
#' @export
p0_thresholds <- function(lambda, sigma2, level = NULL) {
  c0 <- sqrt(2 / pi)
  out <- list(
    p_low = min(c0 * exp(-lambda / (4 * sigma2)), 0.49),
    p_high_star = 1 - c0 * exp(-lambda / sigma2)
  )
  if (!is.null(level)) {
    .check_level(level)
    out$p_high <- min(out$p_high_star, level)
  }
  out
}
