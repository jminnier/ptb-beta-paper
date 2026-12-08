# Perturbation resampling for the adaptive lasso

Fits the adaptive lasso (ALASSO) to the data and approximates its
sampling distribution with the perturbation method of Minnier, Tian and
Cai (2011). The returned object holds the perturbed estimates, from
which
[`confint.ptbreg()`](https://jessicaminnier.com/ptb-beta-paper/reference/confint.ptbreg.md)
and
[`simultaneous_cr()`](https://jessicaminnier.com/ptb-beta-paper/reference/simultaneous_cr.md)
build confidence regions.

## Usage

``` r
ptb_alasso(
  x,
  y,
  family = "gaussian",
  B = 500,
  init = c("ols", "ridge"),
  omega = c("min", "logn"),
  weight_fun = stats::rexp,
  parallel = FALSE,
  progress = FALSE,
  ...
)
```

## Arguments

- x:

  Numeric matrix of predictors (n rows, p columns), without an intercept
  column. Columns are used on their original scale (no standardization),
  as in the paper.

- y:

  Numeric response vector of length n.

- family:

  Model family. Only `"gaussian"` (least-squares linear regression, the
  setting of the paper) is currently implemented; the argument exists so
  that generalized linear models can be added without changing the
  interface.

- B:

  Number of perturbation samples (\\M\\ in the paper). The paper uses
  500.

- init:

  Initial estimator used for the adaptive weights: `"ols"` (default;
  requires n \> p + 1) or `"ridge"`, a ridge regression estimate that
  the paper suggests when p is large relative to n.

- omega:

  Penalty per degree of freedom in the BIC: `"min"` for \\\min(n^{0.1},
  \log n)\\ (default, as in the paper) or `"logn"`.

- weight_fun:

  Function of `n` returning `n` positive perturbation weights with mean
  1 and variance 1. Defaults to
  [`stats::rexp()`](https://rdrr.io/r/stats/Exponential.html).

- parallel:

  Logical; run the perturbations in parallel with future.apply (must be
  installed).

- progress:

  Logical; print a dot every 10 perturbations.

- ...:

  Further arguments passed to
  [`alasso_fit()`](https://jessicaminnier.com/ptb-beta-paper/reference/alasso_fit.md),
  e.g. `nlambda`, `lambda_min_ratio`, `ridge_lambda`.

## Value

An object of class `"ptbreg"`: a list with components

- `fit`:

  The
  [`alasso_fit()`](https://jessicaminnier.com/ptb-beta-paper/reference/alasso_fit.md)
  object for the original data.

- `coefficients`:

  ALASSO estimates \\\hat\beta\\ (named).

- `draws`:

  B x p matrix of perturbed ALASSO estimates \\\hat\beta^\*\\.

- `draws_init`:

  B x p matrix of perturbed initial (OLS) estimates \\\tilde\beta^\*\\.

- `draws_intercept`:

  Perturbed intercepts (length B).

- `draws_lambda`:

  Perturbed tuning parameters \\\lambda^\*\\ (length B).

- `p0`:

  \\\hat P\_{0j}\\: proportion of draws with \\\hat\beta^\*\_j = 0\\.

- `thresholds`:

  List with `p_low` and `p_high_star`, from
  [`p0_thresholds()`](https://jessicaminnier.com/ptb-beta-paper/reference/p0_thresholds.md).

- `n`, `B`, `call`, `failed`:

  Sample size, number of successful perturbations, the call, and the
  number of perturbed fits that failed and were dropped.

## Algorithm

For \\m = 1, \dots, B\\:

1.  Draw \\G_1, \dots, G_n\\ i.i.d. from a positive distribution with
    mean 1 and variance 1 (by default the standard exponential).

2.  Minimize the perturbed least-squares objective \\\tilde L^\*(\theta)
    = n^{-1}\sum_i G_i (y_i - \alpha - x_i^T\beta)^2\\ to get the
    perturbed initial estimate \\\tilde\beta^\*\\ (equation 3).

3.  Minimize the perturbed regularized objective (equation 4), whose
    adaptive weights are \\1/\|\tilde\beta^\*\_j\|\\, with
    \\\lambda^\*\\ re-selected by BIC on the perturbed objective, to get
    \\\hat\beta^\*\_m\\.

Both steps are carried out by
[`alasso_fit()`](https://jessicaminnier.com/ptb-beta-paper/reference/alasso_fit.md)
with `weights = G`. The conditional distribution of \\\hat\beta^\* -
\hat\beta\\ given the data approximates the distribution of
\\\hat\beta - \beta_0\\, including the positive probability that a
coefficient is estimated as exactly zero.

The thresholds \\\hat p\_{low}\\ and \\\hat p^\*\_{high}\\ used by the
confidence regions are computed from the original fit with
[`p0_thresholds()`](https://jessicaminnier.com/ptb-beta-paper/reference/p0_thresholds.md).

## Reproducibility and parallel computing

With `parallel = FALSE` the perturbation weights are drawn sequentially
from R's random number generator, so
[`set.seed()`](https://rdrr.io/r/base/Random.html) before the call makes
the result reproducible. With `parallel = TRUE` the perturbations are
run with
[`future.apply::future_lapply()`](https://future.apply.futureverse.org/reference/future_lapply.html)
using parallel-safe L'Ecuyer-CMRG streams (`future.seed = TRUE`);
results are reproducible under
[`set.seed()`](https://rdrr.io/r/base/Random.html) for any
[`future::plan()`](https://future.futureverse.org/reference/plan.html),
but differ from the sequential draws. Choose the backend with
[`future::plan()`](https://future.futureverse.org/reference/plan.html),
e.g. `future::plan("multisession")`.

## References

Minnier, J., Tian, L. and Cai, T. (2011). A perturbation method for
inference on regularized regression estimates. *Journal of the American
Statistical Association*, 106(496), 1371-1382.
[doi:10.1198/jasa.2011.tm10382](https://doi.org/10.1198/jasa.2011.tm10382)

## See also

[`confint.ptbreg()`](https://jessicaminnier.com/ptb-beta-paper/reference/confint.ptbreg.md),
[`simultaneous_cr()`](https://jessicaminnier.com/ptb-beta-paper/reference/simultaneous_cr.md),
[`bias_correct()`](https://jessicaminnier.com/ptb-beta-paper/reference/bias_correct.md),
[`asym_se()`](https://jessicaminnier.com/ptb-beta-paper/reference/asym_se.md),
[`summary.ptbreg()`](https://jessicaminnier.com/ptb-beta-paper/reference/ptbreg-methods.md),
[`plot.ptbreg()`](https://jessicaminnier.com/ptb-beta-paper/reference/plot.ptbreg.md).

## Examples

``` r
set.seed(1)
dat <- simulate_lm_data(n = 200, beta = c(1, 1, 0.5, 0.5, rep(0, 6)))
pf <- ptb_alasso(dat$x, dat$y, B = 100)
pf
#> Perturbation inference for the adaptive lasso
#>   Call: ptb_alasso(x = dat$x, y = dat$y, B = 100)
#>   n = 200  p = 10  nonzero = 5  perturbations = 100 
#>   lambda (BIC) = 0.991   sigma^2 = 0.9829 
#>   p_low = 0.49   p_high* = 0.7089 
#> 
#>     estimate se_ptb   p0
#> x1    1.0223 0.0581 0.00
#> x2    1.0141 0.0643 0.00
#> x3    0.5171 0.0610 0.00
#> x4    0.3551 0.0625 0.00
#> x5    0.0000 0.0442 0.82
#> x6    0.0000 0.0703 0.63
#> x7    0.0000 0.0518 0.73
#> x8    0.0000 0.0716 0.56
#> x9    0.0765 0.0810 0.32
#> x10   0.0000 0.0309 0.89
#> 
#> Use summary() for confidence regions.
summary(pf)
#> Perturbation inference for the adaptive lasso
#>   n = 200  perturbations = 100  lambda = 0.991  sigma^2 = 0.9829 
#>   p_low = 0.49  p_high = 0.7089  level = 0.95 
#> 
#>     estimate     ols se_ptb se_asym   p0 normal_lower normal_upper
#> x1    1.0223  1.0231 0.0581  0.0694 0.00       0.9084       1.1362
#> x2    1.0141  1.0177 0.0643  0.0657 0.00       0.8880       1.1402
#> x3    0.5171  0.5180 0.0610  0.0637 0.00       0.3976       0.6365
#> x4    0.3551  0.3598 0.0625  0.0639 0.00       0.2326       0.4776
#> x5    0.0000 -0.0144 0.0442  0.0000 0.82       0.0000       0.0000
#> x6    0.0000  0.0458 0.0703  0.0000 0.63      -0.1379       0.1379
#> x7    0.0000  0.0056 0.0518  0.0000 0.73       0.0000       0.0000
#> x8    0.0000  0.0659 0.0716  0.0000 0.56      -0.1403       0.1403
#> x9    0.0765  0.1175 0.0810  0.0447 0.32      -0.0822       0.2352
#> x10   0.0000  0.0222 0.0309  0.0000 0.89       0.0000       0.0000
#>                                       hdr signif
#> x1                         (0.931, 1.150)      *
#> x2                         (0.894, 1.137)      *
#> x3                         (0.391, 0.643)      *
#> x4                         (0.242, 0.461)      *
#> x5                                      0       
#> x6                     0 U (0.046, 0.164)       
#> x7                                      0       
#> x8                     0 U (0.039, 0.164)       
#> x9  (-0.077, -0.027) U 0 U (0.005, 0.280)       
#> x10                                     0       
#> 
#> * HDR region excludes 0
confint(pf, type = "hdr")
#>    term   estimate piece        lower       upper contains_zero   p0 type level
#> 1    x1 1.02230415     1  0.930829923  1.15037102         FALSE 0.00  hdr  0.95
#> 2    x2 1.01408035     1  0.894135158  1.13667931         FALSE 0.00  hdr  0.95
#> 3    x3 0.51707388     1  0.390903119  0.64264929         FALSE 0.00  hdr  0.95
#> 4    x4 0.35510891     1  0.241529658  0.46102498         FALSE 0.00  hdr  0.95
#> 5    x5 0.00000000     1  0.000000000  0.00000000          TRUE 0.82  hdr  0.95
#> 6    x6 0.00000000     1  0.000000000  0.00000000          TRUE 0.63  hdr  0.95
#> 7    x6 0.00000000     2  0.045592990  0.16392781          TRUE 0.63  hdr  0.95
#> 8    x7 0.00000000     1  0.000000000  0.00000000          TRUE 0.73  hdr  0.95
#> 9    x8 0.00000000     1  0.000000000  0.00000000          TRUE 0.56  hdr  0.95
#> 10   x8 0.00000000     2  0.039149668  0.16426211          TRUE 0.56  hdr  0.95
#> 11   x9 0.07646571     1 -0.076566141 -0.02732409          TRUE 0.32  hdr  0.95
#> 12   x9 0.07646571     2  0.000000000  0.00000000          TRUE 0.32  hdr  0.95
#> 13   x9 0.07646571     3  0.005418192  0.27977168          TRUE 0.32  hdr  0.95
#> 14  x10 0.00000000     1  0.000000000  0.00000000          TRUE 0.89  hdr  0.95
```
