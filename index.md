# Mendelian randomization with GWAS summary data

<!-- badges: start -->
[![R-CMD-check](https://github.com/MRCIEU/TwoSampleMR/actions/workflows/check-full.yaml/badge.svg)](https://github.com/MRCIEU/TwoSampleMR/actions/workflows/check-full.yaml)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html) [![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.3298000-blue.svg)](https://doi.org/10.5281/zenodo.3298000)
[![Codecov test coverage](https://codecov.io/gh/MRCIEU/TwoSampleMR/branch/master/graph/badge.svg)](https://app.codecov.io/gh/MRCIEU/TwoSampleMR?branch=master)
[![TwoSampleMR status badge](https://mrcieu.r-universe.dev/badges/TwoSampleMR)](https://mrcieu.r-universe.dev/TwoSampleMR)
<!-- badges: end -->

A package for performing Mendelian randomization using GWAS summary data. It uses the [IEU OpenGWAS database](https://opengwas.io) to obtain data automatically, and a wide range of methods to run the analysis.

## January 2020 major update 

**We have made substantial changes to the package, database and reference panels.** For full details of the changes, please visit <https://mrcieu.github.io/TwoSampleMR/articles/gwas2020.html>

## Version 0.8.0 (alpha): CPRA

Three things change in what you get back from `extract_instruments()` and `extract_outcome_data()`:

- `SNP` is the variant's CPRA, `chromosome:position:REF:ALT` on GRCh38, which names exactly one variant. The rsID is its own column, `rsid.exposure` or `rsid.outcome`.
- Effects are for ALT: `effect_allele` is ALT, `other_allele` is REF, and `beta` and `eaf` are for ALT.
- For Imputed Associations, `r2_pred` and `effective_n` are carried through (with `association_status`), and `mr()` reports `nsnp_imputed`. Nothing is filtered by them.

## Installation

Users running Windows and macOS, to install the latest version of TwoSampleMR please install from our MRC IEU r-universe 

```r
install.packages("TwoSampleMR", repos = c("https://mrcieu.r-universe.dev", "https://cloud.r-project.org"))
```

Users running Linux or WebR please see the [following instructions](https://github.com/MRCIEU/mrcieu.r-universe.dev#readme).

To update the package run the same command again.

### Installing from source

``` r
install.packages("remotes")
remotes::install_github("MRCIEU/TwoSampleMR")
```

To update the package just run the `remotes::install_github("MRCIEU/TwoSampleMR")` command again.

## Docker

A multi-platform docker image containing R with the TwoSampleMR package pre-installed (for both x86_64 and ARM computers) is available here: https://hub.docker.com/r/mrcieu/twosamplemr
