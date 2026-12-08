# Build a minimal "ptbreg" object from hand-made draws so that the
# confidence-region code can be checked against hand calculations.
fake_ptbreg <- function(draws, beta, draws_init = draws, beta_init = beta,
                        lambda = 1, sigma2 = 1, n = 100,
                        xtx = diag(n, length(beta)),
                        draws_lambda = rep(lambda, nrow(draws))) {
  colnames(draws) <- colnames(draws_init) <- names(beta) <- names(beta_init) <-
    paste0("x", seq_along(beta))
  fit <- structure(list(intercept = 0, beta = beta, beta_init = beta_init,
                        lambda = lambda, sigma2 = sigma2, df = sum(beta != 0),
                        xtx = xtx, n = n, sum_w = n, family = "gaussian",
                        init = "ols"), class = "alasso_fit")
  structure(list(fit = fit, coefficients = beta, draws = draws,
                 draws_init = draws_init, draws_intercept = rep(0, nrow(draws)),
                 draws_lambda = draws_lambda, p0 = colMeans(draws == 0),
                 thresholds = p0_thresholds(lambda, sigma2), n = n,
                 B = nrow(draws), failed = 0, call = quote(fake())),
            class = "ptbreg")
}
