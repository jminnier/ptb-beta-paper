# Thresholds for the proportion of perturbed zeros

Computes the thresholds \\\hat p\_{low}\\ and \\\hat p\_{high}\\ that
the confidence regions compare with \\\hat P\_{0j}\\, the proportion of
perturbed estimates equal to zero (Minnier, Tian and Cai 2011, Section 3
and Appendix A.2): \$\$\hat p\_{low} =
\min\\\sqrt{2/\pi}\exp(-n\lambda_n/(4\hat\sigma^2)), 0.49\\,\$\$
\$\$\hat p\_{high} = \min\\1 -
\sqrt{2/\pi}\exp(-n\lambda_n/\hat\sigma^2), 1-\alpha\\.\$\$ In the
paper's univariate derivation (Appendix A.2) a coefficient is set to
zero when its squared initial estimate is below \\\lambda_n\\, which
corresponds to \\n\lambda_n = \lambda\\ on the scale of
[`alasso_fit()`](https://jessicaminnier.com/ptb-beta-paper/reference/alasso_fit.md).
So `lambda` here is the value returned by
[`alasso_fit()`](https://jessicaminnier.com/ptb-beta-paper/reference/alasso_fit.md).

## Usage

``` r
p0_thresholds(lambda, sigma2, level = NULL)
```

## Arguments

- lambda:

  Selected tuning parameter, on the scale of
  [`alasso_fit()`](https://jessicaminnier.com/ptb-beta-paper/reference/alasso_fit.md).

- sigma2:

  Residual variance estimate \\\hat\sigma^2\\.

- level:

  Optional confidence level \\1-\alpha\\. If given, `p_high` is also
  returned, capped at `level`.

## Value

A list with `p_low`, `p_high_star` (the uncapped
\\1-\sqrt{2/\pi}\exp(-\lambda/\hat\sigma^2)\\) and, if `level` is given,
`p_high = min(p_high_star, level)`.

## Examples

``` r
p0_thresholds(lambda = 0.56, sigma2 = 0.3, level = 0.95)
#> $p_low
#> [1] 0.49
#> 
#> $p_high_star
#> [1] 0.8766165
#> 
#> $p_high
#> [1] 0.8766165
#> 
```
