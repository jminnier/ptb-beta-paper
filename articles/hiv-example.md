# HIV drug resistance example

This vignette reproduces the data analysis in Section 4 of Minnier, Tian
and Cai (2011). The question is which mutations in the HIV-1 protease
gene are associated with resistance to the protease inhibitor amprenavir
(APV).

``` r

library(ptbreg)
```

## Data

`hiv_apv` holds 702 isolates from the Stanford HIV Drug Resistance
Database, with the APV fold change and 79 mutation indicators. As in the
paper, we log-transform the outcome and drop mutations present in fewer
than 0.5% of isolates, which leaves 64 predictors.

``` r

y <- log(hiv_apv$APV)
x <- as.matrix(hiv_apv[, -1])
x <- x[, colMeans(x) >= 0.005]
dim(x)
#> [1] 702  64
```

## Fit

The paper uses an OLS initial estimate, BIC for $`\lambda`$ and
$`\lambda^*`$, and $`M = 500`$ perturbations with standard exponential
weights.

``` r

set.seed(103)
pf <- ptb_alasso(x, y, B = 500)
#> Warning in .resolve_control(control = control, nvars = nvars, deprecated =
#> list(thresh = if (!missing(thresh)) thresh, : Passing 'thresh' to glmnet() is
#> deprecated. Use control = list(thresh = ...) instead.
#> Warning in .resolve_control(control = control, nvars = nvars, deprecated =
#> list(thresh = if (!missing(thresh)) thresh, : Passing 'maxit' to glmnet() is
#> deprecated. Use control = list(maxit = ...) instead.
pf$fit$lambda
#> [1] 0.5608606
pf$fit$df
#> [1] 36
```

The selected $`\lambda`$ of 0.56 and the 36 nonzero coefficients agree
with the paper ($`\lambda = 0.56`$, 36 nonzero).

## Which mutations are significant?

A mutation is called significant when its 95% region excludes zero.

``` r

signif_terms <- function(type) {
  ci <- confint(pf, type = type)
  unique(ci$term[!ci$contains_zero])
}
res <- sapply(c("ols", "normal", "hdr", "quantile", "asym"), signif_terms)
lengths(res)
#>      ols   normal      hdr quantile     asym 
#>       26       18       18       16       25
```

The unregularized OLS regions find 26 significant mutations, as in the
paper (26). The perturbation regions are:

``` r

res$hdr
#>  [1] "P10" "P30" "P32" "P33" "P37" "P46" "P47" "P48" "P50" "P54" "P64" "P71"
#> [13] "P76" "P84" "P88" "P89" "P90" "P93"
```

The paper reports that these regions exclude zero for the 13 mutations
found significant by Wu (2009) and for three more, at codons 37, 64 and
93, and that codons 71 and 89 are borderline: significant by the normal
and HDR regions but not by the quantile region. The list above has 18
codons: 37, 64, 93, the borderline pair below, and 13 others. The
borderline pair:

``` r

setdiff(res$hdr, res$quantile)
#> [1] "P71" "P89"
```

## Summary table and figure

``` r

s <- summary(pf)
head(s$coefficients[order(-abs(s$coefficients$estimate)), ], 12)
#>       estimate        ols     se_ptb    se_asym    p0 normal_lower normal_upper
#> P88 -1.2300121 -1.2659279 0.14857641 0.11612181 0.000   -1.5212165   -0.9388077
#> P76  1.1049569  1.0815013 0.21167236 0.15650657 0.000    0.6900867    1.5198271
#> P47  1.0940882  1.1383287 0.25399501 0.21298142 0.000    0.5962672    1.5919093
#> P84  0.9677201  0.9770513 0.09751957 0.08816113 0.000    0.7765852    1.1588549
#> P30  0.8689509  0.9286273 0.17985629 0.13568395 0.000    0.5164390    1.2214627
#> P32  0.7653135  0.7849996 0.17798128 0.17010618 0.000    0.4164766    1.1141504
#> P10  0.7180841  0.7144724 0.07955935 0.08068862 0.000    0.5621506    0.8740176
#> P33  0.6630898  0.6814205 0.10969980 0.09986643 0.000    0.4480821    0.8780975
#> P50  0.6478414  0.6978520 0.26297926 0.15031163 0.018    0.1324115    1.1632712
#> P90  0.6446857  0.6592301 0.09085512 0.07778111 0.000    0.4666130    0.8227585
#> P48  0.6376946  0.6936723 0.18716902 0.15536719 0.006    0.2708501    1.0045392
#> P46  0.4990758  0.4969266 0.08226502 0.07393725 0.000    0.3378393    0.6603123
#>                  hdr signif
#> P88 (-1.524, -0.979)      *
#> P76   (0.639, 1.497)      *
#> P47   (0.647, 1.590)      *
#> P84   (0.802, 1.177)      *
#> P30   (0.581, 1.237)      *
#> P32   (0.430, 1.124)      *
#> P10   (0.572, 0.872)      *
#> P33   (0.471, 0.893)      *
#> P50   (0.150, 1.132)      *
#> P90   (0.458, 0.816)      *
#> P48   (0.305, 1.001)      *
#> P46   (0.341, 0.646)      *
```

The figure below is the analogue of Figure 2 of the paper. It shows
normal and HDR regions for each mutation; shaded rows have simultaneous
regions (CR$`^{Sim}`$) that exclude zero.

``` r

plot(pf, simultaneous = TRUE, main = "Amprenavir: 95% confidence regions")
```

![Normal and HDR confidence regions for 64 HIV protease mutations;
shaded rows have simultaneous regions that exclude
zero.](hiv-example_files/figure-html/unnamed-chunk-9-1.png)

## Comparison with the published analysis

The published numbers were computed with the 2016 code (kept in `paper/`
in the source repository), which fitted the path with **lars**. This
package uses **glmnet** and implements the formulas as printed in the
paper. The differences are:

- the BIC penalty term uses $`1/|\tilde\beta_j\hat\beta_j|`$ as printed,
  not a stabilized version;
- $`\hat p_{high}`$ has no lower bound of 0.5;
- the bias correction uses per-coefficient percentiles of
  $`\tilde\beta^*_j`$ and $`(\hat A_\lambda^{-1})_{jj}`$.

The perturbation draws also differ because the random numbers are used
differently. None of this changes the conclusions above.

## References

Minnier, J., Tian, L. and Cai, T. (2011). A perturbation method for
inference on regularized regression estimates. *Journal of the American
Statistical Association*, 106(496), 1371–1382.

Rhee, S.-Y., Taylor, J., Wadhera, G., Ben-Hur, A., Brutlag, D. L. and
Shafer, R. W. (2006). Genotypic predictors of human immunodeficiency
virus type 1 drug resistance. *PNAS*, 103(46), 17355–17360.

Wu, M. (2009). *A parametric permutation test for regression
coefficients in LASSO regularized regression*. PhD thesis, Department of
Biostatistics, Harvard School of Public Health.
