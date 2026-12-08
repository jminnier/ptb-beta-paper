# Simultaneous confidence regions

Builds a \\(1-\alpha)\\ confidence region meant to cover the whole
coefficient vector at once (Minnier, Tian and Cai 2011, Section 2), as a
product of per-coefficient regions.

## Usage

``` r
simultaneous_cr(object, level = 0.95, type = c("sim", "simhdr", "simols"))
```

## Arguments

- object:

  A `"ptbreg"` object from
  [`ptb_alasso()`](https://jminnier.github.io/ptb-beta-paper/reference/ptb_alasso.md).

- level:

  Confidence level \\1-\alpha\\.

- type:

  Type of simultaneous region; see Details.

## Value

A data frame in the format of
[`confint.ptbreg()`](https://jminnier.github.io/ptb-beta-paper/reference/confint.ptbreg.md),
with attributes `gamma` (\\\gamma\_\alpha\\), `alpha_s` (for `"simhdr"`)
and `active` (names of the coefficients in \\\hat A^\*\\).

## Types of region

Let \\\hat A^\* = \\j : \hat P\_{0j} \< \hat p\_{high}\\\\ and
\\\hat\sigma^\*\_j\\ be the root mean square deviation of
\\\hat\beta^\*\_j\\ around \\\hat\beta_j\\. Let \\\gamma\_\alpha\\ be
the \\(1-\alpha)\\ sample quantile, over the \\B\\ perturbations, of
\\\max\_{j\in\hat
A^\*}\|\hat\beta^\*\_{jm}-\hat\beta_j\|/\hat\sigma^\*\_j\\.

- `"sim"`:

  CR\\^{Sim}\\: \\\\0\\\\ for \\j \notin \hat A^\*\\ and \\\hat\beta_j
  \pm \gamma\_\alpha\hat\sigma^\*\_j\\ for \\j \in \hat A^\*\\.

- `"simhdr"`:

  CR\\^{SimHDR}\\: the per-coefficient HDR regions of
  [`confint.ptbreg()`](https://jminnier.github.io/ptb-beta-paper/reference/confint.ptbreg.md)
  at level \\1-\alpha_s\\, where \\\alpha_s =
  2\\1-\Phi(\gamma\_\alpha)\\\\.

- `"simols"`:

  CR\\^{SimOLS}\\: the same construction applied to the perturbed OLS
  estimates, \\\tilde\beta_j \pm
  \gamma^{OLS}\_\alpha\\\mathrm{sd}(\tilde\beta^\*\_j)\\ over all
  coefficients.

## References

Minnier, J., Tian, L. and Cai, T. (2011). A perturbation method for
inference on regularized regression estimates. *Journal of the American
Statistical Association*, 106(496), 1371-1382.
[doi:10.1198/jasa.2011.tm10382](https://doi.org/10.1198/jasa.2011.tm10382)

## Examples

``` r
set.seed(1)
dat <- simulate_lm_data(n = 200, beta = c(1, 1, 0.5, 0.5, rep(0, 6)))
pf <- ptb_alasso(dat$x, dat$y, B = 100)
simultaneous_cr(pf)
#>    term   estimate piece      lower     upper contains_zero   p0 type level
#> 1    x1 1.02230415     1  0.8629958 1.1816125         FALSE 0.00  sim  0.95
#> 2    x2 1.01408035     1  0.8377949 1.1903658         FALSE 0.00  sim  0.95
#> 3    x3 0.51707388     1  0.3500420 0.6841058         FALSE 0.00  sim  0.95
#> 4    x4 0.35510891     1  0.1838649 0.5263529         FALSE 0.00  sim  0.95
#> 5    x5 0.00000000     1  0.0000000 0.0000000          TRUE 0.82  sim  0.95
#> 6    x6 0.00000000     1 -0.1927431 0.1927431          TRUE 0.63  sim  0.95
#> 7    x7 0.00000000     1  0.0000000 0.0000000          TRUE 0.73  sim  0.95
#> 8    x8 0.00000000     1 -0.1961699 0.1961699          TRUE 0.56  sim  0.95
#> 9    x9 0.07646571     1 -0.1454362 0.2983676          TRUE 0.32  sim  0.95
#> 10  x10 0.00000000     1  0.0000000 0.0000000          TRUE 0.89  sim  0.95
attr(simultaneous_cr(pf, type = "simhdr"), "alpha_s")
#> [1] 0.006137233
```
