#' Methods for perturbation adaptive lasso fits
#'
#' Print, summarize and extract results from a [ptb_alasso()] fit.
#'
#' `summary()` returns, for each coefficient, the adaptive lasso estimate,
#' the OLS initial estimate, the perturbation standard error
#' \eqn{\hat\sigma^*_j}{sigma*_j}, the sandwich standard error ([asym_se()]),
#' \eqn{\hat P_{0j}}{P0_j}, and the normal and HDR regions from
#' [confint.ptbreg()]. A coefficient is flagged as significant (`*`) when its
#' HDR region excludes zero.
#'
#' `vcov()` returns the sample covariance matrix of the perturbed estimates,
#' the covariance estimate proposed in Section 2 of the paper.
#'
#' @param object,x A `"ptbreg"` object from [ptb_alasso()].
#' @param level Confidence level for the regions in the summary.
#' @param digits Number of significant digits to print.
#' @param ... Not used.
#'
#' @return `summary()` returns an object of class `"summary.ptbreg"` with a
#'   `coefficients` data frame and fit information. `coef()` returns the
#'   intercept and coefficients, `vcov()` a p x p matrix and `nobs()` the
#'   sample size.
#'
#' @examples
#' set.seed(1)
#' dat <- simulate_lm_data(n = 200, beta = c(1, 1, 0.5, 0.5, rep(0, 6)))
#' pf <- ptb_alasso(dat$x, dat$y, B = 100)
#' print(pf)
#' s <- summary(pf)
#' s$coefficients
#' coef(pf)
#' round(sqrt(diag(vcov(pf))), 3)
#' @name ptbreg-methods
NULL

#' @rdname ptbreg-methods
#' @export
print.ptbreg <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("Perturbation inference for the adaptive lasso\n")
  cat("  Call: ", paste(deparse(x$call), collapse = " "), "\n", sep = "")
  cat("  n =", x$n, " p =", length(x$coefficients),
      " nonzero =", x$fit$df, " perturbations =", x$B, "\n")
  cat("  lambda (BIC) =", format(x$fit$lambda, digits = digits),
      "  sigma^2 =", format(x$fit$sigma2, digits = digits), "\n")
  cat("  p_low =", format(x$thresholds$p_low, digits = digits),
      "  p_high* =", format(x$thresholds$p_high_star, digits = digits), "\n\n")
  tab <- cbind(estimate = x$coefficients,
               se_ptb = sqrt(colMeans(sweep(x$draws, 2, x$coefficients)^2)),
               p0 = x$p0)
  print(round(tab, digits))
  cat("\nUse summary() for confidence regions.\n")
  invisible(x)
}

#' @rdname ptbreg-methods
#' @export
summary.ptbreg <- function(object, level = 0.95, ...) {
  beta <- object$coefficients
  hdr <- confint.ptbreg(object, level = level, type = "hdr")
  nrm <- confint.ptbreg(object, level = level, type = "normal")
  fmt_region <- function(d) {
    pieces <- ifelse(d$lower == d$upper,
                     formatC(d$lower, digits = 3, format = "fg"),
                     paste0("(", formatC(d$lower, digits = 3, format = "f"), ", ",
                            formatC(d$upper, digits = 3, format = "f"), ")"))
    paste(pieces, collapse = " U ")
  }
  hdr_txt <- vapply(split(hdr, factor(hdr$term, levels = names(beta))),
                    fmt_region, character(1))
  hdr_zero <- vapply(split(hdr$contains_zero, factor(hdr$term, levels = names(beta))),
                     `[`, logical(1), 1)
  nrm1 <- nrm[!duplicated(nrm$term), ]
  coefs <- data.frame(
    estimate = unname(beta),
    ols = unname(object$fit$beta_init),
    se_ptb = sqrt(colMeans(sweep(object$draws, 2, beta)^2)),
    se_asym = unname(asym_se(object)),
    p0 = unname(object$p0),
    normal_lower = nrm1$lower,
    normal_upper = nrm1$upper,
    hdr = unname(hdr_txt),
    signif = ifelse(hdr_zero, "", "*"),
    row.names = names(beta),
    stringsAsFactors = FALSE
  )
  out <- list(call = object$call, coefficients = coefs, level = level,
              lambda = object$fit$lambda, sigma2 = object$fit$sigma2,
              n = object$n, B = object$B,
              p_low = attr(hdr, "p_low"), p_high = attr(hdr, "p_high"))
  class(out) <- "summary.ptbreg"
  out
}

#' @rdname ptbreg-methods
#' @export
print.summary.ptbreg <- function(x, digits = max(3L, getOption("digits") - 3L),
                                 ...) {
  cat("Perturbation inference for the adaptive lasso\n")
  cat("  n =", x$n, " perturbations =", x$B,
      " lambda =", format(x$lambda, digits = digits),
      " sigma^2 =", format(x$sigma2, digits = digits), "\n")
  cat("  p_low =", format(x$p_low, digits = digits),
      " p_high =", format(x$p_high, digits = digits),
      " level =", x$level, "\n\n")
  cf <- x$coefficients
  num <- vapply(cf, is.numeric, logical(1))
  cf[num] <- lapply(cf[num], round, digits = digits)
  print(cf)
  cat("\n* HDR region excludes 0\n")
  invisible(x)
}

#' @rdname ptbreg-methods
#' @export
coef.ptbreg <- function(object, ...) {
  c("(Intercept)" = object$fit$intercept, object$coefficients)
}

#' @rdname ptbreg-methods
#' @importFrom stats vcov
#' @export
vcov.ptbreg <- function(object, ...) {
  stats::cov(object$draws)
}

#' @rdname ptbreg-methods
#' @importFrom stats nobs
#' @export
nobs.ptbreg <- function(object, ...) object$n

#' Plot perturbation confidence regions
#'
#' Draws the confidence regions of each coefficient as horizontal segments, in
#' the style of Figure 2 of Minnier, Tian and Cai (2011). An isolated point
#' \eqn{\{0\}}{{0}} in a region is drawn as an open diamond at zero.
#'
#' @param x A `"ptbreg"` object from [ptb_alasso()].
#' @param types Region types to draw, from those accepted by
#'   [confint.ptbreg()]. Each type is drawn with a small vertical offset.
#' @param level Confidence level.
#' @param parm Coefficients to plot (names or indices). Default: all.
#' @param col Colors, one per type.
#' @param simultaneous If `TRUE`, shade the coefficients whose
#'   CR\eqn{^{Sim}}{^Sim} simultaneous region ([simultaneous_cr()]) excludes zero.
#' @param main,xlab Plot title and x-axis label.
#' @param ... Further graphical parameters passed to [graphics::plot.default()].
#'
#' @return The data frame of plotted regions, invisibly.
#'
#' @examples
#' set.seed(1)
#' dat <- simulate_lm_data(n = 200, beta = c(1, 1, 0.5, 0.5, rep(0, 6)))
#' pf <- ptb_alasso(dat$x, dat$y, B = 100)
#' plot(pf)
#' plot(pf, types = "hdr", simultaneous = TRUE)
#' @export
plot.ptbreg <- function(x, types = c("normal", "hdr"), level = 0.95, parm,
                        col = c("#1b7837", "#762a83", "#e08214", "#2166ac", "#b2182b"),
                        simultaneous = FALSE, main = NULL,
                        xlab = "Coefficient", ...) {
  idx <- .parm_index(x, parm)
  terms <- names(x$coefficients)[idx]
  k <- length(terms)
  regs <- do.call(rbind, lapply(types, function(tp) {
    confint.ptbreg(x, parm = idx, level = level, type = tp)
  }))
  xr <- range(c(0, regs$lower, regs$upper, x$coefficients[idx]))
  offs <- if (length(types) == 1) 0 else seq(-0.2, 0.2, length.out = length(types))
  graphics::plot.default(NA, xlim = xr, ylim = c(0.5, k + 0.5), yaxt = "n",
                         xlab = xlab, ylab = "",
                         main = if (is.null(main)) paste0(100 * level, "% confidence regions") else main,
                         ...)
  if (simultaneous) {
    sim <- simultaneous_cr(x, level = level, type = "sim")
    sig <- terms[!sim$contains_zero[match(terms, sim$term)]]
    for (t in sig) {
      yy <- match(t, terms)
      graphics::rect(xr[1] - diff(xr), yy - 0.45, xr[2] + diff(xr), yy + 0.45,
                     col = "grey90", border = NA)
    }
  }
  graphics::axis(2, at = seq_len(k), labels = terms, las = 1, cex.axis = 0.8)
  graphics::abline(v = 0, lty = 2, col = "grey50")
  for (i in seq_along(types)) {
    d <- regs[regs$type == types[i], ]
    yy <- match(d$term, terms) + offs[i]
    seg <- d$lower != d$upper
    graphics::segments(d$lower[seg], yy[seg], d$upper[seg], yy[seg],
                       col = col[i], lwd = 2)
    graphics::points(d$lower[!seg], yy[!seg], pch = 5, col = col[i])
  }
  graphics::points(x$coefficients[idx], seq_len(k), pch = 19, cex = 0.7)
  graphics::legend("bottomright", legend = types, col = col[seq_along(types)],
                   lwd = 2, bty = "n", cex = 0.8)
  invisible(regs)
}
