# Sandwich standard errors for the adaptive lasso

Computes the local quadratic approximation (LQA) sandwich standard
errors of Fan and Li (2001) and Zou (2006), equation (2) of Minnier,
Tian and Cai (2011). These are the comparison standard errors behind the
`"asym"` regions of
[`confint.ptbreg()`](https://jminnier.github.io/ptb-beta-paper/reference/confint.ptbreg.md).
They are zero for coefficients estimated as zero, which is the
shortcoming the perturbation method addresses.

## Usage

``` r
asym_se(object, sigma2 = NULL)
```

## Arguments

- object:

  A `"ptbreg"` object from
  [`ptb_alasso()`](https://jminnier.github.io/ptb-beta-paper/reference/ptb_alasso.md)
  or an `"alasso_fit"` object from
  [`alasso_fit()`](https://jminnier.github.io/ptb-beta-paper/reference/alasso_fit.md).

- sigma2:

  Error variance to plug in. Defaults to the residual variance of the
  unregularized fit, as in the paper's data example; the paper's
  simulations used the true value.

## Value

Named vector of standard errors (0 where \\\hat\beta_j = 0\\).

## Details

For the least-squares objective of
[`alasso_fit()`](https://jminnier.github.io/ptb-beta-paper/reference/alasso_fit.md)
and the active set \\\hat A = \\j: \hat\beta_j \ne 0\\\\,
\$\$\widehat{\mathrm{cov}}(\hat\beta\_{\hat A}) = \hat\sigma^2 (X\_{\hat
A}^TX\_{\hat A} + \Sigma\_\lambda)^{-1} X\_{\hat A}^TX\_{\hat A}
(X\_{\hat A}^TX\_{\hat A} + \Sigma\_\lambda)^{-1},\$\$ with
\\\Sigma\_\lambda =
\lambda\\\mathrm{diag}\\1/\|\tilde\beta_j\hat\beta_j\|\\\_{j\in\hat A}\\
and \\X\\ the centered design.

## References

Fan, J. and Li, R. (2001). Variable selection via nonconcave penalized
likelihood and its oracle properties. *Journal of the American
Statistical Association*, 96(456), 1348-1360.

Zou, H. (2006). The adaptive lasso and its oracle properties. *Journal
of the American Statistical Association*, 101(476), 1418-1429.

## Examples

``` r
set.seed(1)
dat <- simulate_lm_data(n = 200, beta = c(1, 1, 0.5, 0.5, rep(0, 6)))
asym_se(alasso_fit(dat$x, dat$y))
#>         x1         x2         x3         x4         x5         x6         x7 
#> 0.06935178 0.06567054 0.06366230 0.06391524 0.00000000 0.00000000 0.00000000 
#>         x8         x9        x10 
#> 0.00000000 0.04466820 0.00000000 
```
