# Fit an adaptive lasso linear regression with BIC-selected tuning parameter

Fits the adaptive lasso (ALASSO) estimator of Zou (2006) for a linear
regression model, with an unpenalized intercept, using the initial
estimate \\\tilde\beta\\ (ordinary least squares by default) to build
the adaptive weights \\1/\|\tilde\beta_j\|\\. The tuning parameter
\\\lambda\\ is chosen on a grid by minimizing the
least-squares-approximation BIC of Appendix A.4 of Minnier, Tian and Cai
(2011).

## Usage

``` r
alasso_fit(
  x,
  y,
  weights = NULL,
  family = "gaussian",
  init = c("ols", "ridge"),
  ridge_lambda = NULL,
  omega = c("min", "logn"),
  nlambda = 500,
  lambda_min_ratio = 1e-04,
  thresh = 1e-14,
  keep_path = FALSE
)
```

## Arguments

- x:

  Numeric matrix of predictors (n rows, p columns), without an intercept
  column. Columns are used on their original scale (no standardization),
  as in the paper.

- y:

  Numeric response vector of length n.

- weights:

  Optional nonnegative case weights of length n. `NULL` (default) means
  all weights equal 1.
  [`ptb_alasso()`](https://jminnier.github.io/ptb-beta-paper/reference/ptb_alasso.md)
  passes the perturbation weights \\G_i\\ here.

- family:

  Model family. Only `"gaussian"` (least-squares linear regression, the
  setting of the paper) is currently implemented; the argument exists so
  that generalized linear models can be added without changing the
  interface.

- init:

  Initial estimator used for the adaptive weights: `"ols"` (default;
  requires n \> p + 1) or `"ridge"`, a ridge regression estimate that
  the paper suggests when p is large relative to n.

- ridge_lambda:

  Ridge penalty used when `init = "ridge"`, on the scale of
  \\\frac12\sum w_i r_i^2 + \frac{\kappa}{2}\\\beta\\^2\\. Defaults to
  `1e-3 * sum(weights)`.

- omega:

  Penalty per degree of freedom in the BIC: `"min"` for \\\min(n^{0.1},
  \log n)\\ (default, as in the paper) or `"logn"`.

- nlambda:

  Number of values on the log-spaced \\\lambda\\ grid.

- lambda_min_ratio:

  Smallest \\\lambda\\ on the grid as a fraction of the smallest value
  that sets every coefficient to zero.

- thresh:

  Convergence threshold passed to
  [`glmnet::glmnet()`](https://glmnet.stanford.edu/reference/glmnet.html).
  The default is much smaller than glmnet's so the solutions match the
  exact lasso path closely.

- keep_path:

  If `TRUE`, also return the grid, BIC values and the coefficient path.

## Value

An object of class `"alasso_fit"`, a list with components

- `intercept`:

  Estimated intercept \\\hat\alpha\\.

- `beta`:

  Named vector of ALASSO estimates \\\hat\beta\\.

- `beta_init`:

  Initial (OLS or ridge) estimates \\\tilde\beta\\.

- `intercept_init`:

  Intercept of the initial fit.

- `lambda`:

  Selected \\\lambda\\, on the scale described above.

- `sigma2`:

  Residual variance \\\hat\sigma^2\\ from the initial fit.

- `df`:

  Number of nonzero coefficients.

- `xtx`:

  \\X^TWX\\ for the weighted-centered design.

- `n`, `sum_w`:

  Number of observations and sum of the weights.

- `omega_n`:

  BIC penalty per degree of freedom.

- `path`:

  If `keep_path = TRUE`, a list with `lambda`, `bic` and the p x nlambda
  coefficient matrix `beta`.

## Details

This is the building block of
[`ptb_alasso()`](https://jminnier.github.io/ptb-beta-paper/reference/ptb_alasso.md):
the same function is called once on the original data and once for every
perturbation, with `weights` set to the perturbation weights \\G_i\\.
Both the initial estimate and \\\lambda\\ are recomputed from the
weighted data, as in equations (3)-(4) of the paper.

## Objective function and scale of lambda

The estimator minimizes \$\$\frac{1}{2}\sum\_{i=1}^n w_i (y_i - \alpha -
x_i^T\beta)^2 + \lambda \sum\_{j=1}^p
\frac{\|\beta_j\|}{\|\tilde\beta_j\|}\$\$ over \\(\alpha, \beta)\\. This
is the scale on which the BIC of Appendix A.4 and the thresholds of
Appendix A.2 are written (the paper's \\n\lambda_n\\ in Appendix A.2
equals `lambda` here), and it is the scale reported by the lars package.
Internally the model is fitted with
[`glmnet::glmnet()`](https://glmnet.stanford.edu/reference/glmnet.html)
on the rescaled design \\x_j\|\tilde\beta_j\|\\ with
`standardize = FALSE`; the glmnet tuning parameter equals
`lambda / sum(weights)`.

## BIC

For each \\\lambda\\ on the grid, \$\$\mathrm{BIC}(\lambda) =
\hat\sigma^{-2}(\hat\beta(\lambda)-\tilde\beta)^T \\X^TWX +
\lambda\\\mathrm{diag}(I(\hat\beta_j(\lambda)\ne
0)/\|\tilde\beta_j\hat\beta_j(\lambda)\|)\\
(\hat\beta(\lambda)-\tilde\beta) + \hat q\_\lambda\\\omega_n,\$\$ where
\\X\\ is the (weighted) centered design, \\\hat\sigma^2\\ is the
residual variance from the initial fit, \\\hat q\_\lambda\\ is the
number of nonzero coefficients and \\\omega_n = \min(n^{0.1}, \log n)\\
(`omega = "min"`, the paper's choice) or \\\log n\\ (`omega = "logn"`).
This is the paper's display in Appendix A.4 with the quadratic form
written for the covariance of \\\hat\beta\\ rather than of
\\n^{1/2}\hat\beta\\, so that the quadratic term and the penalty \\\hat
q\_\lambda\omega_n\\ are on the same scale, as in Wang and Leng (2007).

## References

Minnier, J., Tian, L. and Cai, T. (2011). A perturbation method for
inference on regularized regression estimates. *Journal of the American
Statistical Association*, 106(496), 1371-1382.
[doi:10.1198/jasa.2011.tm10382](https://doi.org/10.1198/jasa.2011.tm10382)

Zou, H. (2006). The adaptive lasso and its oracle properties. *Journal
of the American Statistical Association*, 101(476), 1418-1429.

Wang, H. and Leng, C. (2007). Unified LASSO estimation by least squares
approximation. *Journal of the American Statistical Association*,
102(479), 1039-1048.

## See also

[`ptb_alasso()`](https://jminnier.github.io/ptb-beta-paper/reference/ptb_alasso.md)
for perturbation inference built on this fit.

## Examples

``` r
set.seed(1)
dat <- simulate_lm_data(n = 200, beta = c(1, 1, 0.5, 0.5, rep(0, 6)))
fit <- alasso_fit(dat$x, dat$y)
#> Warning: Passing 'thresh' to glmnet() is deprecated. Use control = list(thresh = ...) instead.
#> Warning: Passing 'maxit' to glmnet() is deprecated. Use control = list(maxit = ...) instead.
fit
#> Adaptive lasso fit (gaussian, ols initial estimate)
#>   n = 200  p = 10  nonzero = 5 
#>   lambda (BIC) = 0.991   sigma^2 = 0.9829 
#> 
#>     estimate initial
#> x1    1.0223  1.0231
#> x2    1.0141  1.0177
#> x3    0.5171  0.5180
#> x4    0.3551  0.3598
#> x5    0.0000 -0.0144
#> x6    0.0000  0.0458
#> x7    0.0000  0.0056
#> x8    0.0000  0.0659
#> x9    0.0765  0.1175
#> x10   0.0000  0.0222
coef(fit)
#> (Intercept)          x1          x2          x3          x4          x5 
#>  0.04065754  1.02230415  1.01408035  0.51707388  0.35510891  0.00000000 
#>          x6          x7          x8          x9         x10 
#>  0.00000000  0.00000000  0.00000000  0.07646571  0.00000000 

# The same fit with case weights, as used for one perturbation
g <- rexp(200)
coef(alasso_fit(dat$x, dat$y, weights = g))
#> (Intercept)          x1          x2          x3          x4          x5 
#>  0.03276728  1.03814129  1.02603476  0.58176512  0.34087371  0.00000000 
#>          x6          x7          x8          x9         x10 
#>  0.08703276 -0.10142513 -0.04483785  0.13274292  0.00000000 
```
