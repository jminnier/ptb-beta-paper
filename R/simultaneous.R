#' Simultaneous confidence regions
#'
#' Builds a \eqn{(1-\alpha)}{(1 - alpha)} confidence region meant to cover the whole
#' coefficient vector at once (Minnier, Tian and Cai 2011, Section 2), as a
#' product of per-coefficient regions.
#'
#' @section Types of region:
#' Let \eqn{\hat A^* = \{j : \hat P_{0j} < \hat p_{high}\}}{A* = {j : P0_j < p_high}} and
#' \eqn{\hat\sigma^*_j}{sigma*_j} be the root mean square deviation of
#' \eqn{\hat\beta^*_j}{beta-hat*_j} around \eqn{\hat\beta_j}{beta-hat_j}. Let
#' \eqn{\gamma_\alpha}{gamma_alpha} be the \eqn{(1-\alpha)}{(1 - alpha)} sample quantile, over the
#' \eqn{B}{B} perturbations, of
#' \eqn{\max_{j\in\hat A^*}|\hat\beta^*_{jm}-\hat\beta_j|/\hat\sigma^*_j}{max over j in A* of |beta-hat*_jm - beta-hat_j| / sigma*_j}.
#' \describe{
#'   \item{`"sim"`}{CR\eqn{^{Sim}}{^Sim}: \eqn{\{0\}}{{0}} for \eqn{j \notin \hat A^*}{j not in A*}
#'     and \eqn{\hat\beta_j \pm \gamma_\alpha\hat\sigma^*_j}{beta-hat_j +/- gamma_alpha sigma*_j}
#'     for \eqn{j \in \hat A^*}{j in A*}.}
#'   \item{`"simhdr"`}{CR\eqn{^{SimHDR}}{^SimHDR}: the per-coefficient HDR regions of
#'     [confint.ptbreg()] at level \eqn{1-\alpha_s}{1 - alpha_s}, where
#'     \eqn{\alpha_s = 2\{1-\Phi(\gamma_\alpha)\}}{alpha_s = 2(1 - Phi(gamma_alpha))}.}
#'   \item{`"simols"`}{CR\eqn{^{SimOLS}}{^SimOLS}: the same construction applied to the
#'     perturbed OLS estimates, \eqn{\tilde\beta_j \pm \gamma^{OLS}_\alpha\,\mathrm{sd}(\tilde\beta^*_j)}{beta-tilde_j +/- gamma_OLS sd(beta-tilde*_j)}
#'     over all coefficients.}
#' }
#'
#' @inheritParams confint.ptbreg
#' @param type Type of simultaneous region; see Details.
#'
#' @return A data frame in the format of [confint.ptbreg()], with attributes
#'   `gamma` (\eqn{\gamma_\alpha}{gamma_alpha}), `alpha_s` (for `"simhdr"`) and
#'   `active` (names of the coefficients in \eqn{\hat A^*}{A*}).
#'
#' @references
#' Minnier, J., Tian, L. and Cai, T. (2011). A perturbation method for
#' inference on regularized regression estimates. *Journal of the American
#' Statistical Association*, 106(496), 1371-1382.
#' \doi{10.1198/jasa.2011.tm10382}
#'
#' @examples
#' set.seed(1)
#' dat <- simulate_lm_data(n = 200, beta = c(1, 1, 0.5, 0.5, rep(0, 6)))
#' pf <- ptb_alasso(dat$x, dat$y, B = 100)
#' simultaneous_cr(pf)
#' attr(simultaneous_cr(pf, type = "simhdr"), "alpha_s")
#' @export
simultaneous_cr <- function(object, level = 0.95,
                            type = c("sim", "simhdr", "simols")) {
  if (!inherits(object, "ptbreg")) {
    stop("`object` must be a \"ptbreg\" object from ptb_alasso().", call. = FALSE)
  }
  type <- match.arg(type)
  .check_level(level)
  alpha <- 1 - level
  beta <- object$coefficients

  if (type == "simols") {
    center <- object$fit$beta_init
    s <- apply(object$draws_init, 2, stats::sd)
    gamma <- .sim_gamma(object$draws_init, center, s, seq_along(beta), level)
    rows <- lapply(seq_along(beta), function(j) {
      reg <- list(intervals = cbind(center[j] - gamma * s[j],
                                    center[j] + gamma * s[j]), zero = FALSE)
      .region_rows(names(beta)[j], center[j], reg, object$p0[j])
    })
    out <- .finish_sim(rows, type, level)
    attr(out, "gamma") <- gamma
    attr(out, "active") <- names(beta)
    return(out)
  }

  thr <- p0_thresholds(object$fit$lambda, object$fit$sigma2, level = level)
  active <- which(object$p0 < thr$p_high)                    # A*-hat
  s <- sqrt(colMeans(sweep(object$draws, 2, beta)^2))        # sigma*_j
  gamma <- .sim_gamma(object$draws, beta, s, active, level)

  if (type == "sim") {
    rows <- lapply(seq_along(beta), function(j) {
      reg <- if (j %in% active) {
        list(intervals = cbind(beta[j] - gamma * s[j], beta[j] + gamma * s[j]),
             zero = FALSE)
      } else {
        list(intervals = matrix(0, 0, 2), zero = TRUE)
      }
      .region_rows(names(beta)[j], beta[j], reg, object$p0[j])
    })
    out <- .finish_sim(rows, type, level)
  } else {
    # Per-coefficient HDR at level 1 - alpha_s, where alpha_s is the marginal
    # level that matches the simultaneous normal multiplier gamma.
    alpha_s <- if (is.na(gamma)) alpha else 2 * (1 - stats::pnorm(gamma))
    out <- confint.ptbreg(object, level = 1 - alpha_s, type = "hdr")
    out$type <- type
    out$level <- level
    attr(out, "alpha_s") <- alpha_s
  }
  attr(out, "gamma") <- gamma
  attr(out, "active") <- names(beta)[active]
  out
}

# (1 - alpha) quantile of the maximum standardized deviation over `cols`.
.sim_gamma <- function(draws, center, s, cols, level) {
  cols <- cols[s[cols] > 0]
  if (length(cols) == 0) return(NA_real_)
  dev <- abs(sweep(draws[, cols, drop = FALSE], 2, center[cols]))
  stand <- sweep(dev, 2, s[cols], `/`)
  unname(stats::quantile(apply(stand, 1, max), level))
}

.finish_sim <- function(rows, type, level) {
  out <- do.call(rbind, rows)
  out$type <- type
  out$level <- level
  rownames(out) <- NULL
  out
}
