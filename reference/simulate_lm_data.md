# Simulate data from the linear model used in the paper's simulations

Generates \\y = \alpha + X\beta + \epsilon\\ with standard normal
predictors that have a common pairwise correlation \\\rho\\ and
\\\epsilon \sim N(0, \sigma^2)\\, the design of Section 3 of Minnier,
Tian and Cai (2011).

## Usage

``` r
simulate_lm_data(n, beta, rho = 0, sigma = 1, intercept = 0)
```

## Arguments

- n:

  Sample size.

- beta:

  Vector of true coefficients; its length sets p. The paper uses
  `c(1, 1, 0.5, 0.5, rep(0, p - 4))` with p = 10 or 20.

- rho:

  Common pairwise correlation of the predictors, in \[0, 1).

- sigma:

  Error standard deviation.

- intercept:

  True intercept.

## Value

A list with the n x p matrix `x`, the response `y`, and the true `beta`,
`rho` and `sigma`.

## Details

The predictors are built as \\x\_{ij} = \sqrt{1-\rho}\\z\_{ij} +
\sqrt{\rho}\\z\_{i0}\\ with independent standard normal \\z\\, so each
has variance 1 and every pair has correlation \\\rho\\.

## Examples

``` r
set.seed(1)
dat <- simulate_lm_data(100, beta = c(1, 1, 0.5, 0.5, rep(0, 6)), rho = 0.5)
round(cor(dat$x)[1:3, 1:3], 2)
#>      x1   x2   x3
#> x1 1.00 0.43 0.41
#> x2 0.43 1.00 0.50
#> x3 0.41 0.50 1.00
```
