# Simulation study of Section 3 (Tables 1-3) of
#   Minnier, Tian & Cai (2011). A perturbation method for inference on
#   regularized regression estimates. JASA 106(496), 1371-1382.
#
# Replaces the 2016 scripts 1-, 2- and 3-run-*.R and source-Summary-ALASSO.R
# (kept in paper/original-2016/), which ran on an LSF cluster. This version
# runs on one machine, in parallel through the future framework.
#
# Usage (from the repository root, with ptbreg installed):
#   Rscript paper/simulations.R            # full study (slow: hours)
#   Rscript paper/simulations.R quick      # small check run (about a minute)
#
# Output: paper/output/sim-summary.csv with coverage and mean length of each
# confidence region type, by setting and by size of the true coefficient
# (1, 0.5 or 0), and the empirical vs. estimated standard errors (Table 3).
#
# Numbers will not match the published tables exactly: the package uses
# glmnet rather than lars, the formulas as printed in the paper (see
# paper/README.md), and different random numbers.

library(ptbreg)

args <- commandArgs(trailingOnly = TRUE)
quick <- length(args) > 0 && args[1] == "quick"

# ---- Settings (Section 3) ---------------------------------------------------
grid <- expand.grid(n = c(100, 200, 400), p = c(10, 20), rho = c(0, 0.2, 0.5),
                    sigma = c(1, 2))
nsim <- 1500   # data sets per setting
B <- 500       # perturbations per data set
level <- 0.95
if (quick) {
  grid <- data.frame(n = 200, p = 10, rho = 0.2, sigma = 1)
  nsim <- 40
  B <- 100
}

if (requireNamespace("future.apply", quietly = TRUE)) {
  future::plan("multisession")
  lapply_fun <- function(X, FUN, ...) future.apply::future_lapply(X, FUN, ..., future.seed = TRUE)
} else {
  lapply_fun <- lapply
}

# Coverage indicator and length of a region (data frame from confint()) for
# one coefficient with true value b.
region_stats <- function(ci, term, b) {
  d <- ci[ci$term == term, ]
  c(cover = any(d$lower <= b & d$upper >= b), length = sum(d$upper - d$lower))
}

one_rep <- function(seed, setting) {
  set.seed(seed)
  beta0 <- c(1, 1, 0.5, 0.5, rep(0, setting$p - 4))
  dat <- simulate_lm_data(setting$n, beta0, rho = setting$rho,
                          sigma = setting$sigma)
  pf <- ptb_alasso(dat$x, dat$y, B = B)
  types <- c("normal", "hdr", "quantile", "ols", "asym")
  cis <- lapply(types, function(tp) confint(pf, type = tp, level = level))
  names(cis) <- types
  # Simulations used the true sigma in the sandwich SE (Section 3).
  se_asym <- asym_se(pf, sigma2 = setting$sigma^2)
  z <- qnorm(1 - (1 - level) / 2)
  cis$asym <- do.call(rbind, lapply(seq_along(beta0), function(j) {
    b <- pf$coefficients[j]
    data.frame(term = names(b), lower = b - z * se_asym[j],
               upper = b + z * se_asym[j])
  }))
  sims <- list(sim = simultaneous_cr(pf, level = level, type = "sim"),
               simhdr = simultaneous_cr(pf, level = level, type = "simhdr"),
               simols = simultaneous_cr(pf, level = level, type = "simols"))
  terms <- names(pf$coefficients)
  marg <- do.call(rbind, lapply(names(cis), function(tp) {
    st <- t(vapply(seq_along(beta0), function(j)
      region_stats(cis[[tp]], terms[j], beta0[j]), numeric(2)))
    data.frame(type = tp, j = seq_along(beta0), beta0 = beta0, st)
  }))
  simul <- do.call(rbind, lapply(names(sims), function(tp) {
    st <- vapply(seq_along(beta0), function(j)
      region_stats(sims[[tp]], terms[j], beta0[j]), numeric(2))
    data.frame(type = tp, j = NA, beta0 = NA, cover = all(st["cover", ] == 1),
               length = sum(st["length", ]))
  }))
  se <- data.frame(j = seq_along(beta0), beta0 = beta0,
                   estimate = pf$coefficients,
                   se_ptb = sqrt(colMeans(sweep(pf$draws, 2, pf$coefficients)^2)),
                   se_asym = se_asym)
  list(regions = rbind(marg, simul), se = se)
}

summaries <- list()
for (s in seq_len(nrow(grid))) {
  setting <- grid[s, ]
  message("Setting ", s, "/", nrow(grid), ": ",
          paste(names(setting), setting, sep = "=", collapse = ", "))
  reps <- lapply_fun(seq_len(nsim) + 1e5 * s, one_rep, setting = setting)
  reg <- do.call(rbind, lapply(reps, `[[`, "regions"))
  reg$size <- ifelse(is.na(reg$beta0), "all", format(reg$beta0))
  cov_tab <- aggregate(cbind(cover, length) ~ type + size, data = reg, FUN = mean)
  se <- do.call(rbind, lapply(reps, `[[`, "se"))
  se_tab <- do.call(rbind, lapply(split(se, se$j), function(d) {
    data.frame(type = "se", size = format(d$beta0[1]), cover = sd(d$estimate),
               length = mean(d$se_ptb), se_asym = mean(d$se_asym))
  }))
  se_tab <- aggregate(cbind(cover, length, se_asym) ~ type + size, se_tab, mean)
  names(se_tab)[3:4] <- c("emp_sd", "se_ptb")
  summaries[[s]] <- merge(cbind(setting, cov_tab), cbind(setting, se_tab),
                          all = TRUE)
}
out <- do.call(rbind, summaries)
dir.create("paper/output", showWarnings = FALSE)
write.csv(out, "paper/output/sim-summary.csv", row.names = FALSE)
print(out)
