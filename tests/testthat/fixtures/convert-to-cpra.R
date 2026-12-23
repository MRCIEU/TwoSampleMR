# Converts the recordings of record-fixtures.R (opengwasr 0.3 rows: `alid`, `effect_allele`,
# `other_allele`) to the shape of opengwasr's 0.4.0 rows: `cpra`, `ref`, `alt`, and `r2_pred` and
# `effective_n` for Imputed Associations. Run by hand from the package root; the results are
# committed, tests never call this.
#
# The Data API that served CPRA to record from is not what this ran against, so the CPRAs are made
# from the recorded alleles: an ALID's `A1` is the effect allele and an SNV's REF is not recorded,
# so for an SNV `alt` is the effect allele and `ref` the other (its effect is already for `alt`);
# for an indel an ALID puts REF first, so `ref` is `A1`, `alt` is `A2`, and the effect (recorded for
# `A1`, which is REF) is re-signed for ALT, with `eaf` as one minus it. `r2_pred` of an Imputed
# Association is set to 0.8 and `effective_n` to `n * 0.8`; Observed ones have none.
dir <- "tests/testthat/fixtures"
convert <- function(x) {
  indel <- nchar(x$effect_allele) != nchar(x$other_allele)
  x$ref <- ifelse(indel, x$effect_allele, x$other_allele)
  x$alt <- ifelse(indel, x$other_allele, x$effect_allele)
  x$beta[indel] <- -x$beta[indel]
  x$z[indel] <- -x$z[indel]
  x$eaf[indel] <- 1 - x$eaf[indel]
  x$cpra <- paste(x$chromosome, x$position, x$ref, x$alt, sep = ":")
  imputed <- x$association_status == "imputed"
  x$r2_pred <- ifelse(imputed, 0.8, NA_real_)
  x$effective_n <- ifelse(imputed, x$n * 0.8, NA_real_)
  x$alid <- x$effect_allele <- x$other_allele <- NULL
  first <- c("id", "store_id", "analysis_id", "analysis_label", "cpra", "chromosome", "position", "ref", "alt", "rsid")
  x[, c(first, setdiff(names(x), first))]
}
for (name in c("tophits-bmi", "associations-cad", "tophits-cad")) {
  file <- file.path(dir, paste0(name, ".rds"))
  x <- readRDS(file)
  if ("alid" %in% names(x)) saveRDS(convert(x), file)
}
