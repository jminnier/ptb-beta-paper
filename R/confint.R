#' Confidence regions for adaptive lasso coefficients
#'
#' Builds marginal \eqn{(1-\alpha)}{(1 - alpha)} confidence regions for each coefficient
#' from the perturbed estimates in a [ptb_alasso()] fit (Minnier, Tian and Cai
#' 2011, Section 2), or from the comparison methods used in the paper.
#'
#' @section Types of region:
#' Let \eqn{\hat P_{0j}}{P0_j} be the proportion of perturbed estimates
#' \eqn{\hat\beta^*_j}{beta-hat*_j} equal to zero and
#' \eqn{\hat\sigma^*_j = \{B^{-1}\sum_m(\hat\beta^*_{mj}-\hat\beta_j)^2\}^{1/2}}{sigma*_j = sqrt(mean((beta-hat*_j - beta-hat_j)^2))}.
#' \describe{
#'   \item{`"hdr"`}{CR\eqn{^{HDR}}{^HDR}: the highest density region of the mixed
#'     distribution of \eqn{\hat\beta^*_j}{beta-hat*_j}, which has a point mass at zero.
#'     With \eqn{f^*_j}{f*_j} the kernel density estimate of the nonzero draws
#'     (Gaussian kernel, bandwidth [stats::bw.nrd()], via [hdrcde::hdr()]):
#'     \itemize{
#'       \item \eqn{\{0\}}{{0}} if \eqn{\hat P_{0j} \ge \hat p_{high}}{P0_j >= p_high};
#'       \item the \eqn{(1-\alpha)}{(1 - alpha)} HDR of \eqn{f^*_j}{f*_j} if \eqn{\hat P_{0j} < \alpha}{P0_j < alpha};
#'       \item the \eqn{\{1-\alpha+\alpha(\hat P_{0j}+\hat p_{low})\}}{{1 - alpha + alpha(P0_j + p_low)}} HDR
#'         \eqn{\cup\{0\}}{plus {0}} if \eqn{\alpha \le \hat P_{0j} < \hat p_{low}}{alpha <= P0_j < p_low}
#'         (an inflated region for a weak signal);
#'       \item the \eqn{(1-\alpha-\hat P_{0j})/(1-\hat P_{0j})}{(1 - alpha - P0_j)/(1 - P0_j)} HDR
#'         \eqn{\cup\{0\}}{plus {0}} otherwise.
#'     }
#'     The region can be a union of several intervals and the point 0.}
#'   \item{`"normal"`}{CR\eqn{^N}{^N}: \eqn{\hat\beta_j \pm z_{1-\alpha/2}\hat\sigma^*_j}{beta-hat_j +/- z sigma*_j},
#'     replaced by \eqn{\{0\}}{{0}} when \eqn{\hat P_{0j} \ge \hat p_{high}}{P0_j >= p_high}.}
#'   \item{`"quantile"`}{CR\eqn{^Q}{^Q}: the \eqn{\alpha/2}{alpha/2} and \eqn{1-\alpha/2}{1 - alpha/2}
#'     sample quantiles of \eqn{\hat\beta^*_j}{beta-hat*_j}.}
#'   \item{`"ols"`}{CR\eqn{^{OLS}}{^OLS}: the unregularized comparison
#'     \eqn{\tilde\beta_j \pm z_{1-\alpha/2}\,\mathrm{sd}(\tilde\beta^*_j)}{beta-tilde_j +/- z sd(beta-tilde*_j)}.}
#'   \item{`"asym"`}{CR\eqn{^{Asym}}{^Asym}: \eqn{\hat\beta_j \pm z_{1-\alpha/2}\,\mathrm{se}_j}{beta-hat_j +/- z se_j}
#'     with the local quadratic approximation sandwich standard error of
#'     equation (2) ([asym_se()]); it is \eqn{\{0\}}{{0}} when \eqn{\hat\beta_j = 0}{beta-hat_j = 0}.}
#' }
#' Here \eqn{\hat p_{high} = \min(\hat p^*_{high}, 1-\alpha)}{p_high = min(p*_high, 1 - alpha)} and
#' \eqn{\hat p_{low}}{p_low} come from [p0_thresholds()]. When
#' \eqn{\hat p_{low} < \alpha}{p_low < alpha}, the rule for
#' \eqn{\hat P_{0j} < \alpha}{P0_j < alpha} takes precedence.
#'
#' @param object A `"ptbreg"` object from [ptb_alasso()].
#' @param parm Coefficients to report, by name or index. Default: all.
#' @param level Confidence level \eqn{1-\alpha}{1 - alpha}.
#' @param type Type of region; see Details.
#' @param bias_correct If `TRUE`, shift the `"normal"`, `"hdr"` or
#'   `"quantile"` region of each nonzero coefficient by its estimated bias
#'   from [bias_correct()]. The point \eqn{\{0\}}{{0}} is not shifted.
#' @param ... Not used.
#'
#' @return A data frame with one row per interval, so a coefficient whose
#' region is a union of pieces has several rows. Columns:
#' \describe{
#'   \item{`term`}{Coefficient name.}
#'   \item{`estimate`}{Point estimate (\eqn{\tilde\beta_j}{beta-tilde_j} for `"ols"`,
#'     otherwise \eqn{\hat\beta_j}{beta-hat_j}, bias corrected if requested).}
#'   \item{`piece`}{Index of the interval within the region.}
#'   \item{`lower`, `upper`}{Interval end points. The isolated point
#'     \eqn{\{0\}}{{0}} is a row with `lower = upper = 0`.}
#'   \item{`contains_zero`}{Whether 0 is in the region (same on every row of a term).}
#'   \item{`p0`}{\eqn{\hat P_{0j}}{P0_j}.}
#'   \item{`type`, `level`}{The arguments used.}
#' }
#' Attributes `p_low` and `p_high` give the thresholds used.
#'
#' @references
#' Minnier, J., Tian, L. and Cai, T. (2011). A perturbation method for
#' inference on regularized regression estimates. *Journal of the American
#' Statistical Association*, 106(496), 1371-1382.
#' \doi{10.1198/jasa.2011.tm10382}
#'
#' Hyndman, R. J. (1996). Computing and graphing highest density regions.
#' *The American Statistician*, 50(2), 120-126.
#'
#' @seealso [simultaneous_cr()] for simultaneous regions.
#'
#' @examples
#' set.seed(1)
#' dat <- simulate_lm_data(n = 200, beta = c(1, 1, 0.5, 0.5, rep(0, 6)))
#' pf <- ptb_alasso(dat$x, dat$y, B = 100)
#' confint(pf)                       # HDR regions
#' confint(pf, type = "normal")
#' confint(pf, parm = 1:4, type = "quantile", level = 0.9)
#' @importFrom stats confint
#' @export
confint.ptbreg <- function(object, parm, level = 0.95,
                           type = c("hdr", "normal", "quantile", "ols", "asym"),
                           bias_correct = FALSE, ...) {
  type <- match.arg(type)
  .check_level(level)
  alpha <- 1 - level
  z <- stats::qnorm(1 - alpha / 2)
  thr <- p0_thresholds(object$fit$lambda, object$fit$sigma2, level = level)
  idx <- .parm_index(object, parm)
  beta <- object$coefficients
  p0 <- object$p0

  shift <- rep(0, length(beta))
  if (bias_correct) {
    if (!type %in% c("normal", "hdr", "quantile")) {
      stop("`bias_correct` applies to type \"normal\", \"hdr\" or ",
           "\"quantile\" only.", call. = FALSE)
    }
    shift <- bias_correct(object)$bias
  }

  rows <- lapply(idx, function(j) {
    bj <- object$draws[, j]
    reg <- switch(
      type,
      hdr = .hdr_region(bj, alpha, thr$p_low, thr$p_high),
      normal = {
        if (p0[j] >= thr$p_high) {
          list(intervals = matrix(0, 0, 2), zero = TRUE)
        } else {
          s <- sqrt(mean((bj - beta[j])^2))
          list(intervals = cbind(beta[j] - z * s, beta[j] + z * s),
               zero = FALSE)
        }
      },
      quantile = list(
        intervals = matrix(stats::quantile(bj, c(alpha / 2, 1 - alpha / 2),
                                           names = FALSE), 1),
        zero = FALSE),
      ols = {
        bt <- object$fit$beta_init[j]
        s <- stats::sd(object$draws_init[, j])
        list(intervals = cbind(bt - z * s, bt + z * s), zero = FALSE)
      },
      asym = {
        se <- asym_se(object)[j]
        if (beta[j] == 0) {
          list(intervals = matrix(0, 0, 2), zero = TRUE)
        } else {
          list(intervals = cbind(beta[j] - z * se, beta[j] + z * se),
               zero = FALSE)
        }
      }
    )
    # Bias correction moves the continuous part of the region only.
    if (beta[j] != 0 && shift[j] != 0) reg$intervals <- reg$intervals + shift[j]
    est <- if (type == "ols") object$fit$beta_init[j] else beta[j] + shift[j]
    .region_rows(names(beta)[j], est, reg, p0[j])
  })
  out <- do.call(rbind, rows)
  out$type <- type
  out$level <- level
  rownames(out) <- NULL
  attr(out, "p_low") <- thr$p_low
  attr(out, "p_high") <- thr$p_high
  out
}

# Highest density region for one coefficient (Section 2 of the paper).
#   b       : the B perturbed estimates of beta_j
#   alpha   : 1 - level
#   p_low, p_high : thresholds from p0_thresholds()
# Returns list(intervals = k x 2 matrix, zero = TRUE if {0} is added, case).
.hdr_region <- function(b, alpha, p_low, p_high) {
  p0 <- mean(b == 0)
  nz <- b[b != 0]
  if (p0 >= p_high || length(nz) == 0) {
    # Case 1: strong evidence that beta_j = 0.
    return(list(intervals = matrix(0, 0, 2), zero = TRUE, case = 1L))
  }
  if (p0 < alpha) {
    # Case 4: strong evidence of a nonzero effect; usual 1 - alpha HDR.
    prob <- 1 - alpha
    zero <- FALSE
    case <- 4L
  } else if (p0 < p_low) {
    # Case 3: weak signal; inflate the HDR of the nonzero draws.
    prob <- 1 - alpha + alpha * (p0 + p_low)
    zero <- TRUE
    case <- 3L
  } else {
    # Case 2: moderate evidence of zero; the point mass at 0 supplies P0 of
    # the coverage and the HDR of the nonzero draws supplies the rest.
    prob <- (1 - alpha - p0) / (1 - p0)
    zero <- TRUE
    case <- 2L
  }
  list(intervals = .hdr_intervals(nz, prob), zero = zero, case = case)
}

# HDR of a continuous sample at coverage `prob` (in (0, 1)), returned as a
# k x 2 matrix of disjoint intervals.
.hdr_intervals <- function(x, prob) {
  if (length(x) < 3 || stats::sd(x) == 0) {
    # Too few distinct values for a density estimate.
    return(matrix(range(x), 1))
  }
  h <- stats::bw.nrd(x)
  if (!is.finite(h) || h <= 0) h <- stats::bw.nrd0(x)
  prob <- min(max(prob, 1e-6), 1 - 1e-6)
  res <- hdrcde::hdr(x, prob = 100 * prob, h = h)$hdr
  ends <- as.numeric(res[1, ])
  ends <- ends[!is.na(ends)]
  matrix(ends, ncol = 2, byrow = TRUE)
}

# Turn a region (intervals + optional {0}) into data frame rows.
.region_rows <- function(term, estimate, reg, p0) {
  iv <- reg$intervals
  if (isTRUE(reg$zero)) {
    in_iv <- nrow(iv) > 0 && any(iv[, 1] <= 0 & iv[, 2] >= 0)
    if (!in_iv) iv <- rbind(iv, c(0, 0))
  }
  iv <- iv[order(iv[, 1]), , drop = FALSE]
  contains_zero <- any(iv[, 1] <= 0 & iv[, 2] >= 0)
  data.frame(term = term, estimate = unname(estimate),
             piece = seq_len(nrow(iv)), lower = iv[, 1], upper = iv[, 2],
             contains_zero = contains_zero, p0 = unname(p0),
             stringsAsFactors = FALSE)
}

# Resolve `parm` (names or indices) to column indices.
.parm_index <- function(object, parm) {
  nms <- names(object$coefficients)
  if (missing(parm) || is.null(parm)) return(seq_along(nms))
  if (is.character(parm)) {
    bad <- setdiff(parm, nms)
    if (length(bad)) stop("Unknown coefficient(s): ", paste(bad, collapse = ", "),
                          call. = FALSE)
    return(match(parm, nms))
  }
  if (!is.numeric(parm) || any(parm < 1 | parm > length(nms))) {
    stop("`parm` must be coefficient names or indices between 1 and ",
         length(nms), ".", call. = FALSE)
  }
  as.integer(parm)
}
