# Paper replication code

Code for the simulations and data analysis in

> Minnier, J., Tian, L. and Cai, T. (2011). A perturbation method for inference
> on regularized regression estimates. *Journal of the American Statistical
> Association*, 106(496), 1371–1382. doi:10.1198/jasa.2011.tm10382

This folder is not part of the installed package (it is in `.Rbuildignore`).

| File | What it does |
|---|---|
| `hiv-analysis.R` | Section 4: HIV amprenavir analysis with **ptbreg** (`Rscript paper/hiv-analysis.R`). |
| `simulations.R` | Section 3: simulation study with **ptbreg**. `Rscript paper/simulations.R quick` for a short check run. |
| `original-2016/` | The scripts published in 2016 (git tag `v0.0-paper-scripts-2016`), unchanged. |

## From the 2016 scripts to the package

| 2016 code (`original-2016/`) | ptbreg |
|---|---|
| `Est.ALASSO()` in `functions-regression.R` (lars) | `alasso_fit()` (glmnet) |
| perturbation loop in `1-run-ResampleALASSO-simulations.R` | `ptb_alasso()` |
| `p0.lo`, `p0.hi` globals | `p0_thresholds()` |
| `myhdrfun.ci.new()`, `myhdrfun.ci.new2()` | `confint(type = "hdr")` |
| normal, quantile and OLS intervals in `source-Summary-ALASSO.R` | `confint(type = "normal" / "quantile" / "ols")` |
| Zou sandwich SD in `ALASSO-HIVexample-May2012.R` | `asym_se()`, `confint(type = "asym")` |
| `simulci()`, `simulci.alp()` | `simultaneous_cr(type = "sim" / "simhdr" / "simols")` |
| bias estimate in `ALASSO-HIVexample-May2012.R` | `bias_correct()` |
| `SIM.FUN()` | `simulate_lm_data()` |
| `PI_DATA.cleaned.txt` | `hiv_apv` |

The 2016 scripts do not run as published:
* script 1 sources a missing `functions.R` and uses `numsets` before it is defined;
* script 3 uses `mypaste()`, which is not defined;
* the confidence region functions read the globals `p0.hi` and `p0.lo`;
* `lasso2` is no longer on CRAN.

## Differences from the published numbers

The package follows the formulas as printed in the paper. The 2016 code
differed from them in a few places:

| | 2016 code | ptbreg (paper) |
|---|---|---|
| `p_high` | `max(0.5, min(1 - sqrt(2/pi) exp(-lambda/sigma2), 0.95))` | `min(1 - sqrt(2/pi) exp(-lambda/sigma2), 1 - alpha)` |
| BIC penalty term | `1 / (|beta_init| max(|beta|, |beta_init|/sqrt(n)))` | `1 / |beta_init beta|` |
| Bias correction | percentiles of all perturbed OLS estimates pooled; a full row of `A^-1` | per-coefficient percentiles; `(A_lambda^-1)_jj` on the active set |
| Lasso path | lars, 2000-point grid | glmnet, 500-point grid |

Notes on reading the paper:
* **Scale of λ.** `lambda` is on the scale of
  `(1/2) RSS + lambda * sum |beta_j| / |beta_init_j|`. That is the scale of the
  BIC, the matrices in Appendices A.3–A.4, and the thresholds in Appendix A.2,
  where `n * lambda_n = lambda`. It is also the scale lars reports, so the
  paper's λ = 0.56 for the HIV data is directly comparable.
* **BIC.** The quadratic term is written for the covariance of β̂ rather than of
  √n β̂, so that it is on the same scale as `q * omega_n`, as in Wang and
  Leng (2007).
* **Bias correction.** The leading factor is the mean of the perturbed λ*, as
  in the 2016 code. The paper prints it as the mean of β̂*.

With these choices the HIV analysis gives the paper's results:
* λ = 0.56;
* 36 nonzero coefficients;
* 26 mutations significant by CR^OLS;
* codons 37, 64 and 93 newly significant;
* codons 71 and 89 significant by the normal and HDR regions but not the
  quantile region.
