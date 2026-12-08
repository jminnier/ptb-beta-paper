# Getting started with ptbreg

The adaptive lasso (ALASSO) selects variables by setting some
coefficients exactly to zero. That makes inference hard: the sampling
distribution of each estimate has a point mass at zero, and the usual
sandwich standard error is zero for every coefficient that was dropped.
**ptbreg** implements the perturbation method of Minnier, Tian and Cai
(2011), which approximates the whole sampling distribution, point mass
included, and turns it into confidence regions.

``` r

library(ptbreg)
```

## Simulated data

We use the design from Section 3 of the paper: two large effects, two
moderate effects and six noise variables, with correlated normal
predictors.

``` r

set.seed(2011)
beta0 <- c(1, 1, 0.5, 0.5, rep(0, 6))
dat <- simulate_lm_data(n = 200, beta = beta0, rho = 0.2, sigma = 1)
```

## Fitting

[`ptb_alasso()`](https://jessicaminnier.com/ptb-beta-paper/reference/ptb_alasso.md)
fits the ALASSO with an OLS initial estimate and a BIC-selected tuning
parameter, then repeats the fit `B` times on data reweighted by
independent standard exponential weights $`G_i`$. In each perturbation
both the initial estimate and $`\lambda`$ are recomputed.

``` r

pf <- ptb_alasso(dat$x, dat$y, B = 500)
#> Warning in .resolve_control(control = control, nvars = nvars, deprecated =
#> list(thresh = if (!missing(thresh)) thresh, : Passing 'thresh' to glmnet() is
#> deprecated. Use control = list(thresh = ...) instead.
#> Warning in .resolve_control(control = control, nvars = nvars, deprecated =
#> list(thresh = if (!missing(thresh)) thresh, : Passing 'maxit' to glmnet() is
#> deprecated. Use control = list(maxit = ...) instead.
pf
#> Perturbation inference for the adaptive lasso
#>   Call: ptb_alasso(x = dat$x, y = dat$y, B = 500)
#>   n = 200  p = 10  nonzero = 6  perturbations = 500 
#>   lambda (BIC) = 0.7202   sigma^2 = 1.079 
#>   p_low = 0.49   p_high* = 0.5906 
#> 
#>     estimate se_ptb    p0
#> x1    1.0061 0.0788 0.000
#> x2    1.0405 0.0725 0.000
#> x3    0.4379 0.0767 0.000
#> x4    0.4604 0.0695 0.000
#> x5    0.0000 0.0589 0.720
#> x6   -0.1706 0.1040 0.140
#> x7    0.0000 0.0757 0.620
#> x8    0.1684 0.0985 0.164
#> x9    0.0000 0.0636 0.702
#> x10   0.0000 0.0653 0.654
#> 
#> Use summary() for confidence regions.
```

`p0` is $`\hat P_{0j}`$, the proportion of perturbed estimates that are
exactly zero. The noise variables have large $`\hat P_{0j}`$; the
signals have values near zero. The thresholds $`\hat p_{low}`$ and
$`\hat p_{high}`$ decide how this point mass enters the regions.

## Confidence regions

[`summary()`](https://rdrr.io/r/base/summary.html) reports the normal
and highest density regions (HDR) together with the sandwich standard
error for comparison:

``` r

summary(pf)
#> Perturbation inference for the adaptive lasso
#>   n = 200  perturbations = 500  lambda = 0.7202  sigma^2 = 1.079 
#>   p_low = 0.49  p_high = 0.5906  level = 0.95 
#> 
#>     estimate     ols se_ptb se_asym    p0 normal_lower normal_upper
#> x1    1.0061  1.0147 0.0788  0.0783 0.000       0.8517       1.1606
#> x2    1.0405  1.0464 0.0725  0.0744 0.000       0.8985       1.1825
#> x3    0.4379  0.4524 0.0767  0.0800 0.000       0.2876       0.5883
#> x4    0.4604  0.4813 0.0695  0.0762 0.000       0.3243       0.5965
#> x5    0.0000  0.0055 0.0589  0.0000 0.720       0.0000       0.0000
#> x6   -0.1706 -0.2032 0.1040  0.0723 0.140      -0.3744       0.0332
#> x7    0.0000 -0.0654 0.0757  0.0000 0.620       0.0000       0.0000
#> x8    0.1684  0.1998 0.0985  0.0766 0.164      -0.0247       0.3615
#> x9    0.0000  0.0059 0.0636  0.0000 0.702       0.0000       0.0000
#> x10   0.0000  0.0237 0.0653  0.0000 0.654       0.0000       0.0000
#>                      hdr signif
#> x1        (0.855, 1.169)      *
#> x2        (0.911, 1.188)      *
#> x3        (0.299, 0.592)      *
#> x4        (0.338, 0.594)      *
#> x5                     0       
#> x6  (-0.388, -0.038) U 0       
#> x7                     0       
#> x8    0 U (0.057, 0.360)       
#> x9                     0       
#> x10                    0       
#> 
#> * HDR region excludes 0
```

[`confint()`](https://rdrr.io/r/stats/confint.html) returns a data frame
with one row per interval. An HDR region can be a union of an interval
and the point $`\{0\}`$, which shows up as a row with
`lower = upper = 0`:

``` r

ci <- confint(pf, type = "hdr")
ci[ci$term %in% c("x3", "x4", "x5"), ]
#>   term  estimate piece     lower     upper contains_zero   p0 type level
#> 3   x3 0.4379424     1 0.2987185 0.5918395         FALSE 0.00  hdr  0.95
#> 4   x4 0.4603836     1 0.3378337 0.5939585         FALSE 0.00  hdr  0.95
#> 5   x5 0.0000000     1 0.0000000 0.0000000          TRUE 0.72  hdr  0.95
```

Other types are `"normal"`, `"quantile"`, `"ols"` (the unregularized
comparison) and `"asym"` (the sandwich interval):

``` r

confint(pf, parm = c("x1", "x4"), type = "quantile")
#>   term  estimate piece     lower     upper contains_zero p0     type level
#> 1   x1 1.0061414     1 0.8560852 1.1699201         FALSE  0 quantile  0.95
#> 2   x4 0.4603836     1 0.3440825 0.6085551         FALSE  0 quantile  0.95
confint(pf, parm = c("x1", "x4"), type = "asym")
#>   term  estimate piece     lower     upper contains_zero p0 type level
#> 1   x1 1.0061414     1 0.8527193 1.1595636         FALSE  0 asym  0.95
#> 2   x4 0.4603836     1 0.3110685 0.6096988         FALSE  0 asym  0.95
```

## Simultaneous regions

To cover all coefficients at once,
[`simultaneous_cr()`](https://jessicaminnier.com/ptb-beta-paper/reference/simultaneous_cr.md)
widens the normal regions by the $`(1-\alpha)`$ quantile
$`\gamma_\alpha`$ of the maximum standardized deviation over the
coefficients that are not set to $`\{0\}`$:

``` r

sim <- simultaneous_cr(pf)
attr(sim, "gamma")
#> [1] 2.498553
sim[!duplicated(sim$term), c("term", "lower", "upper", "contains_zero")]
#>    term       lower     upper contains_zero
#> 1    x1  0.80920549 1.2030774         FALSE
#> 2    x2  0.85943149 1.2215352         FALSE
#> 3    x3  0.24628341 0.6296015         FALSE
#> 4    x4  0.28685185 0.6339154         FALSE
#> 5    x5  0.00000000 0.0000000          TRUE
#> 6    x6 -0.43038189 0.0892052          TRUE
#> 7    x7  0.00000000 0.0000000          TRUE
#> 8    x8 -0.07778555 0.4145281          TRUE
#> 9    x9  0.00000000 0.0000000          TRUE
#> 10  x10  0.00000000 0.0000000          TRUE
```

`type = "simhdr"` gives HDR regions at the marginal level
$`1-\alpha_s`$, with $`\alpha_s = 2\{1-\Phi(\gamma_\alpha)\}`$.

## Plot

``` r

plot(pf, simultaneous = TRUE)
```

![Normal and HDR confidence regions for each simulated coefficient, with
shaded rows for coefficients whose simultaneous region excludes
zero.](ptbreg_files/figure-html/unnamed-chunk-9-1.png)

Each row shows the normal and HDR regions; open diamonds are the
isolated point $`\{0\}`$, and shaded rows are coefficients whose
simultaneous region excludes zero.

## Bias correction

The ALASSO shrinks moderate effects towards zero in finite samples.
[`bias_correct()`](https://jessicaminnier.com/ptb-beta-paper/reference/bias_correct.md)
estimates this bias from the perturbation draws (Appendix A.3 of the
paper):

``` r

bias_correct(pf)
#>    term   estimate         bias estimate_bc
#> 1    x1  1.0061414  0.003194891   1.0093363
#> 2    x2  1.0404833  0.002841450   1.0433248
#> 3    x3  0.4379424  0.006633524   0.4445760
#> 4    x4  0.4603836  0.005791770   0.4661754
#> 5    x5  0.0000000  0.000000000   0.0000000
#> 6    x6 -0.1705883 -0.010641725  -0.1812301
#> 7    x7  0.0000000  0.000000000   0.0000000
#> 8    x8  0.1683713  0.011831776   0.1802031
#> 9    x9  0.0000000  0.000000000   0.0000000
#> 10  x10  0.0000000  0.000000000   0.0000000
```

## Parallel computing

Perturbations are independent, so they can be run in parallel with the
**future** framework:

``` r

future::plan("multisession", workers = 4)
set.seed(1)
pf <- ptb_alasso(dat$x, dat$y, B = 500, parallel = TRUE)
```

## Scale of $`\lambda`$

`lambda` is reported on the scale of the objective
$`\tfrac12\sum_i (y_i - \alpha - x_i^\top\beta)^2 + \lambda\sum_j |\beta_j|/|\tilde\beta_j|`$,
the scale of the BIC and the thresholds in the paper’s appendix and the
scale reported by the **lars** package. See
[`?alasso_fit`](https://jessicaminnier.com/ptb-beta-paper/reference/alasso_fit.md)
for details.

## Reference

Minnier, J., Tian, L. and Cai, T. (2011). A perturbation method for
inference on regularized regression estimates. *Journal of the American
Statistical Association*, 106(496), 1371–1382.
<https://doi.org/10.1198/jasa.2011.tm10382>
