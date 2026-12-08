# HIV drug resistance example of Section 4 (Figures 1-2) of
#   Minnier, Tian & Cai (2011). A perturbation method for inference on
#   regularized regression estimates. JASA 106(496), 1371-1382.
#
# Replaces paper/original-2016/ALASSO-HIVexample-May2012.R.
# Usage (from the repository root, with ptbreg installed):
#   Rscript paper/hiv-analysis.R
# Writes paper/output/hiv-regions.csv and paper/output/hiv-regions.pdf.

library(ptbreg)

# Outcome log(APV); drop mutations with prevalence < 0.5% (64 remain).
y <- log(hiv_apv$APV)
x <- as.matrix(hiv_apv[, -1])
x <- x[, colMeans(x) >= 0.005]

set.seed(103)
pf <- ptb_alasso(x, y, B = 500)
print(pf$fit)

types <- c("ols", "asym", "normal", "quantile", "hdr")
regions <- do.call(rbind, lapply(types, function(tp) confint(pf, type = tp)))
regions <- rbind(regions,
                 simultaneous_cr(pf, type = "sim"),
                 simultaneous_cr(pf, type = "simhdr"))

signif <- tapply(!regions$contains_zero, list(regions$term, regions$type), any)
cat("\nNumber of significant mutations by region type:\n")
print(colSums(signif))
cat("\nSignificant by HDR:", rownames(signif)[signif[, "hdr"]], "\n")

dir.create("paper/output", showWarnings = FALSE)
write.csv(regions, "paper/output/hiv-regions.csv", row.names = FALSE)
pdf("paper/output/hiv-regions.pdf", width = 7, height = 11)
plot(pf, simultaneous = TRUE, main = "Amprenavir: 95% confidence regions")
dev.off()
