# Bias-corrected adaptive lasso estimates

Estimates the finite-sample shrinkage bias of each nonzero adaptive
lasso coefficient from the perturbation draws and returns bias-corrected
estimates (Minnier, Tian and Cai 2011, Appendix A.3).

## Usage

``` r
bias_correct(object)
```

## Arguments

- object:

  A `"ptbreg"` object from
  [`ptb_alasso()`](https://jessicaminnier.com/ptb-beta-paper/reference/ptb_alasso.md).

## Value

A data frame with columns `term`, `estimate` (\\\hat\beta_j\\), `bias`
(0 for coefficients estimated as zero) and `estimate_bc`.

## Details

The corrected estimate is \\\hat\beta^{BC}\_j = \hat\beta_j +
I(\hat\beta_j \ne 0)\\\widehat{\mathrm{bias}}\_j\\, with
\$\$\widehat{\mathrm{bias}}\_j = \bar\lambda^\*\\ s_j\\ \frac{(\hat
A\_\lambda^{-1})\_{jj}}{n\max(\|\hat\xi\_{7.5,j}\|,
\|\hat\xi\_{97.5,j}\|)},\$\$ where

- \\\bar\lambda^\*\\ is the mean of the perturbed tuning parameters;

- \\s_j = -1\\ if more perturbed estimates \\\hat\beta^\*\_j\\ are
  negative than positive and \\+1\\ otherwise;

- \\\hat A\_\lambda = n^{-1}\\X\_{\hat A}^TX\_{\hat A} +
  \lambda\\\mathrm{diag}(1/\tilde\beta_j^2)\\\\ on the active set \\\hat
  A\\ (Cai, Huang and Tian 2009);

- \\\hat\xi\_{r,j}\\ is the \\r\\th percentile of the perturbed initial
  estimates \\\tilde\beta^\*\_j\\, so the denominator is a stabilized
  \\\|\tilde\beta_j\|\\.

This is the first-order bias of the adaptive lasso, \\-\lambda
(X^TX)^{-1}\mathrm{sign}(\beta)/\|\tilde\beta\|\\, estimated from the
perturbation draws. The paper prints the leading factor as the mean of
\\\hat\beta^\*\_j\\; the authors' code uses the mean of \\\lambda^\*\\,
which is the factor that gives the expression the units of a
coefficient, and that is what is implemented here.

## References

Minnier, J., Tian, L. and Cai, T. (2011). A perturbation method for
inference on regularized regression estimates. *Journal of the American
Statistical Association*, 106(496), 1371-1382.
[doi:10.1198/jasa.2011.tm10382](https://doi.org/10.1198/jasa.2011.tm10382)

Cai, T., Huang, J. and Tian, L. (2009). Regularized estimation for the
accelerated failure time model. *Biometrics*, 65(2), 394-404.

## Examples

``` r
set.seed(1)
dat <- simulate_lm_data(n = 200, beta = c(1, 1, 0.5, 0.5, rep(0, 6)), sigma = 2)
pf <- ptb_alasso(dat$x, dat$y, B = 100)
bias_correct(pf)
#>    term  estimate        bias estimate_bc
#> 1    x1 1.0383167 0.009402016   1.0477187
#> 2    x2 1.0210274 0.008488871   1.0295162
#> 3    x3 0.5199358 0.013341254   0.5332771
#> 4    x4 0.1549273 0.018389920   0.1733172
#> 5    x5 0.0000000 0.000000000   0.0000000
#> 6    x6 0.0000000 0.000000000   0.0000000
#> 7    x7 0.0000000 0.000000000   0.0000000
#> 8    x8 0.0000000 0.000000000   0.0000000
#> 9    x9 0.1605775 0.017732663   0.1783102
#> 10  x10 0.0000000 0.000000000   0.0000000
```
