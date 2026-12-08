# ptbreg: Perturbation Inference for Regularized Regression Estimates

Implements the perturbation resampling method of Minnier, Tian and Cai
(2011) for inference on adaptive lasso (ALASSO) estimates in linear
regression.

## Details

Regularized estimators such as the adaptive lasso set some coefficients
exactly to zero, so their sampling distributions have a point mass at
zero and standard errors from the usual sandwich formula are zero for
those coefficients. The perturbation method reweights the data with
i.i.d. positive weights, refits both the initial and the regularized
estimators (re-tuning \\\lambda\\ by BIC each time), and uses the
resulting draws to build confidence regions that can include the point
zero.

## Main functions

- [`ptb_alasso()`](https://jminnier.github.io/ptb-beta-paper/reference/ptb_alasso.md):

  Fit the adaptive lasso and draw perturbation samples.

- [`confint.ptbreg()`](https://jminnier.github.io/ptb-beta-paper/reference/confint.ptbreg.md):

  Marginal regions: highest density (HDR), normal, quantile, and the OLS
  and sandwich comparisons.

- [`simultaneous_cr()`](https://jminnier.github.io/ptb-beta-paper/reference/simultaneous_cr.md):

  Simultaneous regions: Sim, SimHDR, SimOLS.

- [`bias_correct()`](https://jminnier.github.io/ptb-beta-paper/reference/bias_correct.md):

  Bias-corrected estimates.

- [`alasso_fit()`](https://jminnier.github.io/ptb-beta-paper/reference/alasso_fit.md):

  A single adaptive lasso fit with BIC tuning.

- [`plot.ptbreg()`](https://jminnier.github.io/ptb-beta-paper/reference/plot.ptbreg.md),
  [`summary.ptbreg()`](https://jminnier.github.io/ptb-beta-paper/reference/ptbreg-methods.md):

  Display results.

## References

Minnier, J., Tian, L. and Cai, T. (2011). A perturbation method for
inference on regularized regression estimates. *Journal of the American
Statistical Association*, 106(496), 1371-1382.
[doi:10.1198/jasa.2011.tm10382](https://doi.org/10.1198/jasa.2011.tm10382)

## See also

Useful links:

- <https://github.com/jminnier/ptb-beta-paper>

- <https://jminnier.github.io/ptb-beta-paper/>

- Report bugs at <https://github.com/jminnier/ptb-beta-paper/issues>

## Author

**Maintainer**: Jessica Minnier <minnier@ohsu.edu>
([ORCID](https://orcid.org/0000-0002-3527-2757))

Other contributors:

- Lu Tian \[contributor\]

- Tianxi Cai \[contributor\]
