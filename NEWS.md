# ptbreg (development version)

* Pass glmnet's convergence settings through `control = list(...)` on
  glmnet >= 5.0, which removes its deprecation warnings for `thresh` and
  `maxit`. Older glmnet versions still get them as direct arguments.

# ptbreg 0.1.0

* First release as an R package. Replaces the 2016 replication scripts, which
  are kept unchanged in `paper/original-2016/`.
* `ptb_alasso()` fits the adaptive lasso and draws perturbation samples;
  `alasso_fit()` is the single BIC-tuned fit underneath.
* `confint()` gives HDR, normal, quantile, OLS and sandwich regions;
  `simultaneous_cr()` gives the Sim, SimHDR and SimOLS regions;
  `bias_correct()` gives bias-corrected estimates.
* The path is now fitted with glmnet instead of lars and lasso2.
* Formulas follow the published paper. The differences from the 2016 code are:
  * no 0.5 floor on `p_high`;
  * the BIC term uses `1/|beta_init * beta|` as printed;
  * the bias correction uses per-coefficient percentiles and the diagonal of
    the inverse of `A_lambda`.
* Includes the HIV amprenavir data (`hiv_apv`) and two vignettes.
