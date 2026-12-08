# Build data/hiv_apv.rda from the cleaned Stanford HIVdb file used in
# Minnier, Tian and Cai (2011), Section 4.
#
# inst/extdata/PI_DATA.cleaned.txt holds the 702 isolates with a measured
# amprenavir (APV) fold change and 79 binary protease-mutation indicators.
# It was derived from the public genotype-phenotype data of Rhee et al. (2006),
# https://hivdb.stanford.edu/pages/published_analysis/genophenoPNAS2006/
# (file PI_DATA.txt). The script that converted mutation letters to 0/1
# indicators was not kept; the cleaned file is the one used for the paper.
#
# Run from the package root:  source("data-raw/hiv_apv.R")

hiv_apv <- utils::read.table("inst/extdata/PI_DATA.cleaned.txt", header = TRUE)
stopifnot(nrow(hiv_apv) == 702, ncol(hiv_apv) == 80, names(hiv_apv)[1] == "APV")
hiv_apv[-1] <- lapply(hiv_apv[-1], as.integer)
usethis::use_data(hiv_apv, overwrite = TRUE, compress = "xz")
