# HIV-1 protease mutations and amprenavir resistance

Genotype-phenotype data on HIV-1 isolates from the Stanford HIV Drug
Resistance Database, analyzed in Section 4 of Minnier, Tian and Cai
(2011). Each row is an isolate with its measured susceptibility to the
protease inhibitor amprenavir (APV) and indicators of mutations at
protease codons.

## Usage

``` r
hiv_apv
```

## Format

A data frame with 702 rows and 80 columns. The first column, `APV`, is
the fold change in amprenavir IC50 relative to wild type. The other 79
columns, `P2` to `P98`, are 0/1 indicators of a mutation at the numbered
protease codon. Codons with no mutations in these isolates are not
included.

## Source

Stanford HIV Drug Resistance Database (<https://hivdb.stanford.edu>),
genotype-phenotype data set of Rhee et al. (2006), restricted to
isolates with a measured APV fold change. The cleaned file is in
`system.file("extdata", "PI_DATA.cleaned.txt", package = "ptbreg")` and
is imported by `data-raw/hiv_apv.R` in the source repository.

## Details

In the paper the outcome is `log(APV)` and the 15 mutations present in
fewer than 0.5% of isolates are removed, leaving 64 predictors (see the
example below and
[`vignette("hiv-example", package = "ptbreg")`](https://jessicaminnier.com/ptb-beta-paper/articles/hiv-example.md)).

## References

Rhee, S.-Y., Gonzales, M. J., Kantor, R., Betts, B. J., Ravela, J. and
Shafer, R. W. (2003). Human immunodeficiency virus reverse transcriptase
and protease sequence database. *Nucleic Acids Research*, 31(1),
298-303.

Rhee, S.-Y., Taylor, J., Wadhera, G., Ben-Hur, A., Brutlag, D. L. and
Shafer, R. W. (2006). Genotypic predictors of human immunodeficiency
virus type 1 drug resistance. *Proceedings of the National Academy of
Sciences*, 103(46), 17355-17360.

Minnier, J., Tian, L. and Cai, T. (2011). A perturbation method for
inference on regularized regression estimates. *Journal of the American
Statistical Association*, 106(496), 1371-1382.
[doi:10.1198/jasa.2011.tm10382](https://doi.org/10.1198/jasa.2011.tm10382)

## Examples

``` r
dim(hiv_apv)
#> [1] 702  80
y <- log(hiv_apv$APV)
x <- as.matrix(hiv_apv[, -1])
x <- x[, colMeans(x) >= 0.005]   # drop mutations with prevalence < 0.5%
dim(x)
#> [1] 702  64
```
