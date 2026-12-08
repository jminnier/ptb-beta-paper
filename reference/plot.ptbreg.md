# Plot perturbation confidence regions

Draws the confidence regions of each coefficient as horizontal segments,
in the style of Figure 2 of Minnier, Tian and Cai (2011). An isolated
point \\\\0\\\\ in a region is drawn as an open diamond at zero.

## Usage

``` r
# S3 method for class 'ptbreg'
plot(
  x,
  types = c("normal", "hdr"),
  level = 0.95,
  parm,
  col = c("#1b7837", "#762a83", "#e08214", "#2166ac", "#b2182b"),
  simultaneous = FALSE,
  main = NULL,
  xlab = "Coefficient",
  ...
)
```

## Arguments

- x:

  A `"ptbreg"` object from
  [`ptb_alasso()`](https://jminnier.github.io/ptb-beta-paper/reference/ptb_alasso.md).

- types:

  Region types to draw, from those accepted by
  [`confint.ptbreg()`](https://jminnier.github.io/ptb-beta-paper/reference/confint.ptbreg.md).
  Each type is drawn with a small vertical offset.

- level:

  Confidence level.

- parm:

  Coefficients to plot (names or indices). Default: all.

- col:

  Colors, one per type.

- simultaneous:

  If `TRUE`, shade the coefficients whose CR\\^{Sim}\\ simultaneous
  region
  ([`simultaneous_cr()`](https://jminnier.github.io/ptb-beta-paper/reference/simultaneous_cr.md))
  excludes zero.

- main, xlab:

  Plot title and x-axis label.

- ...:

  Further graphical parameters passed to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html).

## Value

The data frame of plotted regions, invisibly.

## Examples

``` r
set.seed(1)
dat <- simulate_lm_data(n = 200, beta = c(1, 1, 0.5, 0.5, rep(0, 6)))
pf <- ptb_alasso(dat$x, dat$y, B = 100)
plot(pf)

plot(pf, types = "hdr", simultaneous = TRUE)
```
