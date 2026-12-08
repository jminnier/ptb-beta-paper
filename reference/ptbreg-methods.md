# Methods for perturbation adaptive lasso fits

Print, summarize and extract results from a
[`ptb_alasso()`](https://jminnier.github.io/ptb-beta-paper/reference/ptb_alasso.md)
fit.

## Usage

``` r
# S3 method for class 'ptbreg'
print(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'ptbreg'
summary(object, level = 0.95, ...)

# S3 method for class 'summary.ptbreg'
print(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'ptbreg'
coef(object, ...)

# S3 method for class 'ptbreg'
vcov(object, ...)

# S3 method for class 'ptbreg'
nobs(object, ...)
```

## Arguments

- digits:

  Number of significant digits to print.

- ...:

  Not used.

- object, x:

  A `"ptbreg"` object from
  [`ptb_alasso()`](https://jminnier.github.io/ptb-beta-paper/reference/ptb_alasso.md).

- level:

  Confidence level for the regions in the summary.

## Value

[`summary()`](https://rdrr.io/r/base/summary.html) returns an object of
class `"summary.ptbreg"` with a `coefficients` data frame and fit
information. [`coef()`](https://rdrr.io/r/stats/coef.html) returns the
intercept and coefficients,
[`vcov()`](https://rdrr.io/r/stats/vcov.html) a p x p matrix and
[`nobs()`](https://rdrr.io/r/stats/nobs.html) the sample size.

## Details

[`summary()`](https://rdrr.io/r/base/summary.html) returns, for each
coefficient, the adaptive lasso estimate, the OLS initial estimate, the
perturbation standard error \\\hat\sigma^\*\_j\\, the sandwich standard
error
([`asym_se()`](https://jminnier.github.io/ptb-beta-paper/reference/asym_se.md)),
\\\hat P\_{0j}\\, and the normal and HDR regions from
[`confint.ptbreg()`](https://jminnier.github.io/ptb-beta-paper/reference/confint.ptbreg.md).
A coefficient is flagged as significant (`*`) when its HDR region
excludes zero.

[`vcov()`](https://rdrr.io/r/stats/vcov.html) returns the sample
covariance matrix of the perturbed estimates, the covariance estimate
proposed in Section 2 of the paper.

## Examples

``` r
set.seed(1)
dat <- simulate_lm_data(n = 200, beta = c(1, 1, 0.5, 0.5, rep(0, 6)))
pf <- ptb_alasso(dat$x, dat$y, B = 100)
print(pf)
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
s <- summary(pf)
s$coefficients
#>       estimate         ols     se_ptb    se_asym   p0 normal_lower normal_upper
#> x1  1.02230415  1.02311284 0.05813416 0.06935178 0.00    0.9083633    1.1362450
#> x2  1.01408035  1.01772391 0.06432935 0.06567054 0.00    0.8879971    1.1401636
#> x3  0.51707388  0.51802191 0.06095259 0.06366230 0.00    0.3976090    0.6365388
#> x4  0.35510891  0.35980745 0.06248965 0.06391524 0.00    0.2326315    0.4775864
#> x5  0.00000000 -0.01441199 0.04415179 0.00000000 0.82    0.0000000    0.0000000
#> x6  0.00000000  0.04583561 0.07033501 0.00000000 0.63   -0.1378541    0.1378541
#> x7  0.00000000  0.00558520 0.05178038 0.00000000 0.73    0.0000000    0.0000000
#> x8  0.00000000  0.06591993 0.07158550 0.00000000 0.56   -0.1403050    0.1403050
#> x9  0.07646571  0.11751704 0.08097552 0.04466820 0.32   -0.0822434    0.2351748
#> x10 0.00000000  0.02218592 0.03086204 0.00000000 0.89    0.0000000    0.0000000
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
coef(pf)
#> (Intercept)          x1          x2          x3          x4          x5 
#>  0.04065754  1.02230415  1.01408035  0.51707388  0.35510891  0.00000000 
#>          x6          x7          x8          x9         x10 
#>  0.00000000  0.00000000  0.00000000  0.07646571  0.00000000 
round(sqrt(diag(vcov(pf))), 3)
#>    x1    x2    x3    x4    x5    x6    x7    x8    x9   x10 
#> 0.056 0.065 0.061 0.063 0.044 0.060 0.052 0.057 0.081 0.031 
```
