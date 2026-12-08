# Confidence regions for adaptive lasso coefficients

Builds marginal \\(1-\alpha)\\ confidence regions for each coefficient
from the perturbed estimates in a
[`ptb_alasso()`](https://jminnier.github.io/ptb-beta-paper/reference/ptb_alasso.md)
fit (Minnier, Tian and Cai 2011, Section 2), or from the comparison
methods used in the paper.

## Usage

``` r
# S3 method for class 'ptbreg'
confint(
  object,
  parm,
  level = 0.95,
  type = c("hdr", "normal", "quantile", "ols", "asym"),
  bias_correct = FALSE,
  ...
)
```

## Arguments

- object:

  A `"ptbreg"` object from
  [`ptb_alasso()`](https://jminnier.github.io/ptb-beta-paper/reference/ptb_alasso.md).

- parm:

  Coefficients to report, by name or index. Default: all.

- level:

  Confidence level \\1-\alpha\\.

- type:

  Type of region; see Details.

- bias_correct:

  If `TRUE`, shift the `"normal"`, `"hdr"` or `"quantile"` region of
  each nonzero coefficient by its estimated bias from
  [`bias_correct()`](https://jminnier.github.io/ptb-beta-paper/reference/bias_correct.md).
  The point \\\\0\\\\ is not shifted.

- ...:

  Not used.

## Value

A data frame with one row per interval, so a coefficient whose region is
a union of pieces has several rows. Columns:

- `term`:

  Coefficient name.

- `estimate`:

  Point estimate (\\\tilde\beta_j\\ for `"ols"`, otherwise
  \\\hat\beta_j\\, bias corrected if requested).

- `piece`:

  Index of the interval within the region.

- `lower`, `upper`:

  Interval end points. The isolated point \\\\0\\\\ is a row with
  `lower = upper = 0`.

- `contains_zero`:

  Whether 0 is in the region (same on every row of a term).

- `p0`:

  \\\hat P\_{0j}\\.

- `type`, `level`:

  The arguments used.

Attributes `p_low` and `p_high` give the thresholds used.

## Types of region

Let \\\hat P\_{0j}\\ be the proportion of perturbed estimates
\\\hat\beta^\*\_j\\ equal to zero and \\\hat\sigma^\*\_j =
\\B^{-1}\sum_m(\hat\beta^\*\_{mj}-\hat\beta_j)^2\\^{1/2}\\.

- `"hdr"`:

  CR\\^{HDR}\\: the highest density region of the mixed distribution of
  \\\hat\beta^\*\_j\\, which has a point mass at zero. With \\f^\*\_j\\
  the kernel density estimate of the nonzero draws (Gaussian kernel,
  bandwidth [`stats::bw.nrd()`](https://rdrr.io/r/stats/bandwidth.html),
  via
  [`hdrcde::hdr()`](https://pkg.robjhyndman.com/hdrcde/reference/hdr.html)):

  - \\\\0\\\\ if \\\hat P\_{0j} \ge \hat p\_{high}\\;

  - the \\(1-\alpha)\\ HDR of \\f^\*\_j\\ if \\\hat P\_{0j} \< \alpha\\;

  - the \\\\1-\alpha+\alpha(\hat P\_{0j}+\hat p\_{low})\\\\ HDR
    \\\cup\\0\\\\ if \\\alpha \le \hat P\_{0j} \< \hat p\_{low}\\ (an
    inflated region for a weak signal);

  - the \\(1-\alpha-\hat P\_{0j})/(1-\hat P\_{0j})\\ HDR \\\cup\\0\\\\
    otherwise.

  The region can be a union of several intervals and the point 0.

- `"normal"`:

  CR\\^N\\: \\\hat\beta_j \pm z\_{1-\alpha/2}\hat\sigma^\*\_j\\,
  replaced by \\\\0\\\\ when \\\hat P\_{0j} \ge \hat p\_{high}\\.

- `"quantile"`:

  CR\\^Q\\: the \\\alpha/2\\ and \\1-\alpha/2\\ sample quantiles of
  \\\hat\beta^\*\_j\\.

- `"ols"`:

  CR\\^{OLS}\\: the unregularized comparison \\\tilde\beta_j \pm
  z\_{1-\alpha/2}\\\mathrm{sd}(\tilde\beta^\*\_j)\\.

- `"asym"`:

  CR\\^{Asym}\\: \\\hat\beta_j \pm z\_{1-\alpha/2}\\\mathrm{se}\_j\\
  with the local quadratic approximation sandwich standard error of
  equation (2)
  ([`asym_se()`](https://jminnier.github.io/ptb-beta-paper/reference/asym_se.md));
  it is \\\\0\\\\ when \\\hat\beta_j = 0\\.

Here \\\hat p\_{high} = \min(\hat p^\*\_{high}, 1-\alpha)\\ and \\\hat
p\_{low}\\ come from
[`p0_thresholds()`](https://jminnier.github.io/ptb-beta-paper/reference/p0_thresholds.md).
When \\\hat p\_{low} \< \alpha\\, the rule for \\\hat P\_{0j} \<
\alpha\\ takes precedence.

## References

Minnier, J., Tian, L. and Cai, T. (2011). A perturbation method for
inference on regularized regression estimates. *Journal of the American
Statistical Association*, 106(496), 1371-1382.
[doi:10.1198/jasa.2011.tm10382](https://doi.org/10.1198/jasa.2011.tm10382)

Hyndman, R. J. (1996). Computing and graphing highest density regions.
*The American Statistician*, 50(2), 120-126.

## See also

[`simultaneous_cr()`](https://jminnier.github.io/ptb-beta-paper/reference/simultaneous_cr.md)
for simultaneous regions.

## Examples

``` r
set.seed(1)
dat <- simulate_lm_data(n = 200, beta = c(1, 1, 0.5, 0.5, rep(0, 6)))
pf <- ptb_alasso(dat$x, dat$y, B = 100)
confint(pf)                       # HDR regions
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
confint(pf, type = "normal")
#>    term   estimate piece      lower     upper contains_zero   p0   type level
#> 1    x1 1.02230415     1  0.9083633 1.1362450         FALSE 0.00 normal  0.95
#> 2    x2 1.01408035     1  0.8879971 1.1401636         FALSE 0.00 normal  0.95
#> 3    x3 0.51707388     1  0.3976090 0.6365388         FALSE 0.00 normal  0.95
#> 4    x4 0.35510891     1  0.2326315 0.4775864         FALSE 0.00 normal  0.95
#> 5    x5 0.00000000     1  0.0000000 0.0000000          TRUE 0.82 normal  0.95
#> 6    x6 0.00000000     1 -0.1378541 0.1378541          TRUE 0.63 normal  0.95
#> 7    x7 0.00000000     1  0.0000000 0.0000000          TRUE 0.73 normal  0.95
#> 8    x8 0.00000000     1 -0.1403050 0.1403050          TRUE 0.56 normal  0.95
#> 9    x9 0.07646571     1 -0.0822434 0.2351748          TRUE 0.32 normal  0.95
#> 10  x10 0.00000000     1  0.0000000 0.0000000          TRUE 0.89 normal  0.95
confint(pf, parm = 1:4, type = "quantile", level = 0.9)
#>   term  estimate piece     lower     upper contains_zero p0     type level
#> 1   x1 1.0223042     1 0.9534275 1.1255053         FALSE  0 quantile   0.9
#> 2   x2 1.0140804     1 0.9151787 1.1191473         FALSE  0 quantile   0.9
#> 3   x3 0.5170739     1 0.4152304 0.6165658         FALSE  0 quantile   0.9
#> 4   x4 0.3551089     1 0.2550671 0.4474747         FALSE  0 quantile   0.9
```
