# ptbreg

**ptbreg** gives confidence regions for adaptive lasso regression
coefficients using the perturbation resampling method of

> Minnier, J., Tian, L. and Cai, T. (2011). A perturbation method for
> inference on regularized regression estimates. *Journal of the
> American Statistical Association*, 106(496), 1371–1382.
> [doi:10.1198/jasa.2011.tm10382](https://doi.org/10.1198/jasa.2011.tm10382)

The adaptive lasso sets some coefficients exactly to zero, so the
standard sandwich standard error is zero for every dropped variable. The
perturbation method refits the model on randomly reweighted data,
re-tuning the penalty by BIC each time. The resulting draws approximate
the full sampling distribution, including its point mass at zero, and
give normal, quantile and highest density regions that can contain the
point zero, plus simultaneous regions and a bias correction.

## Installation

``` r

# install.packages("remotes")
remotes::install_github("jminnier/ptb-beta-paper", build_vignettes = TRUE)
```

## Example

``` r

library(ptbreg)

set.seed(2011)
dat <- simulate_lm_data(n = 200, beta = c(1, 1, 0.5, 0.5, rep(0, 6)), rho = 0.2)
pf <- ptb_alasso(dat$x, dat$y, B = 500)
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

``` r

plot(pf, simultaneous = TRUE)
```

![Normal and HDR confidence regions for ten simulated coefficients; x1
to x4 exclude zero and the noise coefficients are the point
zero.](reference/figures/README-plot-1.png)

See
[`vignette("ptbreg")`](https://jessicaminnier.com/ptb-beta-paper/articles/ptbreg.md)
for a tour and
[`vignette("hiv-example")`](https://jessicaminnier.com/ptb-beta-paper/articles/hiv-example.md)
for the HIV drug resistance analysis from the paper.

## Paper replication code

The original 2016 scripts are in
[`paper/original-2016/`](https://jessicaminnier.com/ptb-beta-paper/paper/original-2016/)
(tag `v0.0-paper-scripts-2016`). Updated scripts that use the package
are in [`paper/`](https://jessicaminnier.com/ptb-beta-paper/paper/); see
[`paper/README.md`](https://jessicaminnier.com/ptb-beta-paper/paper/README.md).

## License

GPL (\>= 3); see
[LICENSE.md](https://jessicaminnier.com/ptb-beta-paper/LICENSE.md).
Copyright (C) 2010–2026 Jessica Minnier.
