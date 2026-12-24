
<!-- README.md is generated from README.Rmd. Please edit that file -->

# Mendelian randomization with GWAS summary data

<!-- badges: start -->

[![R-CMD-check](https://github.com/MRCIEU/TwoSampleMR/actions/workflows/check-full.yaml/badge.svg)](https://github.com/MRCIEU/TwoSampleMR/actions/workflows/check-full.yaml)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.3298000-blue.svg)](https://doi.org/10.5281/zenodo.3298000)
[![Codecov test
coverage](https://codecov.io/gh/MRCIEU/TwoSampleMR/branch/master/graph/badge.svg)](https://app.codecov.io/gh/MRCIEU/TwoSampleMR?branch=master)
[![TwoSampleMR status
badge](https://mrcieu.r-universe.dev/badges/TwoSampleMR)](https://mrcieu.r-universe.dev/TwoSampleMR)
<!-- badges: end -->

A package for performing Mendelian randomization using GWAS summary
data. It uses the [IEU OpenGWAS database](https://opengwas.io) to obtain
data automatically, and a wide range of methods to run the analysis.

## ALPHA version 0.8.0 - early release of new OpenGWAS infrastructure

The version on this branch replaces the `ieugwasr` package with the new
`opengwasr` package, which provides access to an overhauled OpenGWAS
data architecture.

Three things change in what you get back from `extract_instruments()`
and `extract_outcome_data()`:

- `SNP` is the variant’s CPRA, `chromosome:position:REF:ALT` on GRCh38,
  which names exactly one variant. The rsID is its own column,
  `rsid.exposure` or `rsid.outcome`.
- Effects are for ALT: `effect_allele` is ALT, `other_allele` is REF,
  and `beta` and `eaf` are for ALT.
- For Imputed Associations, `r2_pred` and `effective_n` are carried
  through (with `association_status`), and `mr()` reports
  `nsnp_imputed`. Nothing is filtered by them.

Your own data joins opengwasr's by CPRA too. Read it with its GRCh38 `chr` and `pos`, put it on CPRAs with `align_data()`, and harmonise as usual (`harmonise_data()` stops with an error of class `twosamplemr_snp_mismatch` if one side's `SNP` is rsIDs and the other's CPRAs):

```r
exposure_dat <- read_exposure_data("my_gwas.txt", chr_col = "chr", pos_col = "pos") |>
  align_data()
outcome_dat <- extract_outcome_data(exposure_dat$SNP, "ebi-a-GCST003116")
dat <- harmonise_data(exposure_dat, outcome_dat)
```

## Installation

Users running Windows and macOS, to install the latest version of
TwoSampleMR please install from our MRC IEU r-universe

``` r
remotes::install_github("MRCIEU/TwoSampleMR@0.8.0")
```

## Documentation

**Full documentation available here:**
<https://mrcieu.github.io/TwoSampleMR/>
