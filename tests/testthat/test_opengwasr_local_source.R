# TwoSampleMR's data functions on an opengwasr Local Source (opengwas/opengwasr#36, #67): opengwasr's
# bundled 0.4.0 example Store Release (`dense_c`, GWAS Store `contract`, Analyses a, b and c) and its
# synthetic PLINK Reference. Nothing is mocked. They skip without a Python with ogquery
# (RETICULATE_PYTHON), and the PLINK ones without a PLINK binary.

a_id <- "contract:a"
b_id <- "contract:b"
c_id <- "contract:c"
cpra_regex <- "^[0-9XYMT]+:[0-9]+:[ACGT]+:[ACGT]+$"

# Variants of the release with an Imputed Association in `contract:a` (32 of the first 300).
some_cpras <- function(n = 300) example_variants()$cpra[seq_len(n)]

# --- Identity and alleles -------------------------------------------------------------------------

test_that("extract_instruments() returns CPRA SNP, rsid, and ALT-signed effects, as opengwasr's rows", {
  skip_if_no_local()
  src <- example_local()
  got <- suppressWarnings(extract_instruments(c(a_id, b_id), src = src, clump = 0, p1 = 5e-4))
  hits <- suppressWarnings(opengwasr::og_tophits(src, c(a_id, b_id), threshold = 5e-4, limit = 10000, clump = FALSE))
  expect_equal(nrow(got), nrow(hits))
  got <- got[order(got$id.exposure, got$SNP), ]
  hits <- hits[order(hits$id, hits$cpra), ]
  expect_equal(got$SNP, hits$cpra)
  expect_true(all(grepl(cpra_regex, got$SNP)))
  expect_equal(got$rsid.exposure, hits$rsid)
  expect_true(anyNA(got$rsid.exposure))
  expect_equal(got$effect_allele.exposure, hits$alt)
  expect_equal(got$other_allele.exposure, hits$ref)
  expect_equal(got$beta.exposure, hits$beta)
  expect_equal(got$eaf.exposure, hits$eaf)
  expect_equal(got$r2_pred.exposure, hits$r2_pred)
  expect_equal(got$effective_n.exposure, hits$effective_n)
  expect_false(any(grepl("^clump_", names(got))))
})

test_that("extract_outcome_data() returns CPRA SNP and rsid, by CPRA or by rsID, and carries r2_pred and effective_n", {
  skip_if_no_local()
  src <- example_local()
  cpras <- some_cpras()
  got <- suppressMessages(extract_outcome_data(cpras, a_id, src = src))
  assoc <- suppressWarnings(opengwasr::og_associations(src, cpras, a_id))
  assoc <- assoc[!is.na(assoc$beta), ]
  got <- got[order(got$SNP), ]
  assoc <- assoc[order(assoc$cpra), ]
  expect_equal(got$SNP, assoc$cpra)
  expect_equal(got$rsid.outcome, assoc$rsid)
  expect_equal(got$effect_allele.outcome, assoc$alt)
  expect_equal(got$other_allele.outcome, assoc$ref)
  expect_equal(got$association_status.outcome, assoc$association_status)
  expect_equal(got$r2_pred.outcome, assoc$r2_pred)
  expect_equal(got$effective_n.outcome, assoc$effective_n)
  imputed <- got$association_status.outcome == "imputed"
  expect_gt(sum(imputed), 0)
  expect_true(all(got$r2_pred.outcome[imputed] > 0 & got$r2_pred.outcome[imputed] < 1))
  expect_equal(got$effective_n.outcome[imputed], got$samplesize.outcome[imputed] * got$r2_pred.outcome[imputed])
  expect_true(all(is.na(got$r2_pred.outcome[!imputed])))

  # An rsID is answered with the CPRA it names.
  rs <- na.omit(got$rsid.outcome)[1:3]
  by_rsid <- suppressMessages(extract_outcome_data(rs, a_id, src = src))
  expect_equal(sort(by_rsid$rsid.outcome), sort(rs))
  expect_true(all(grepl(cpra_regex, by_rsid$SNP)))
})

# --- Pipeline -------------------------------------------------------------------------------------

# Exposure b and outcome a over variants of the release, some of whose outcome Associations are Imputed.
local_pipeline_dat <- function(src) {
  cpras <- some_cpras()
  exposure <- suppressMessages(extract_outcome_data(cpras, b_id, src = src))
  exposure <- convert_outcome_to_exposure(exposure[exposure$pval.outcome < 0.2, ])
  outcome <- suppressMessages(extract_outcome_data(exposure$SNP, a_id, src = src))
  list(exposure = exposure, outcome = outcome)
}

test_that("harmonise_data() and mr() carry r2_pred and effective_n, filter nothing, and count Imputed Associations", {
  skip_if_no_local()
  src <- example_local()
  d <- local_pipeline_dat(src)
  h <- suppressMessages(harmonise_data(d$exposure, d$outcome))
  expect_equal(nrow(h), nrow(d$outcome))
  for (column in c("rsid.outcome", "r2_pred.outcome", "effective_n.outcome")) {
    expect_true(column %in% names(h), info = column)
  }
  expect_equal(sort(h$r2_pred.outcome), sort(d$outcome$r2_pred.outcome))
  expect_equal(sort(h$effective_n.outcome), sort(d$outcome$effective_n.outcome))
  keep <- h$mr_keep
  res <- suppressMessages(mr(h, method_list = "mr_ivw"))
  expect_equal(res$nsnp_imputed, sum(h$association_status.outcome[keep] == "imputed"))
  expect_gt(res$nsnp_imputed, 0)
  # IVW by hand, over the SNPs kept: nothing is reweighted by r2_pred.
  bx <- h$beta.exposure[keep]
  by <- h$beta.outcome[keep]
  w <- 1 / h$se.outcome[keep]^2
  expect_equal(res$b, sum(w * bx * by) / sum(w * bx^2), tolerance = 1e-8)
})

# --- Clumping -------------------------------------------------------------------------------------

test_that("with no LD resource, clumping with opengwasr's defaults is refused, and clump = 0 works", {
  skip_if_no_local()
  src <- example_local()
  expect_error(extract_instruments(a_id, src = src, p1 = 5e-4), class = "opengwasr_ld_resource_required")
  dat <- suppressWarnings(extract_instruments(a_id, src = src, clump = 0, p1 = 5e-4))
  expect_gt(nrow(dat), 0)
  expect_error(clump_data(dat, src = src), class = "opengwasr_ld_resource_required")
  expect_error(ld_matrix(dat$SNP, src = src), class = "opengwasr_ld_resource_required")
})

test_that("with a PLINK Reference and no r2 or kb, opengwasr's refusal reaches the user", {
  skip_if_no_local_plink()
  src <- example_local(plink = TRUE)
  expect_error(extract_instruments(a_id, src = src, p1 = 5e-4), class = "opengwasr_plink_settings_required")
  expect_error(extract_instruments(a_id, src = src, p1 = 5e-4, r2 = 0.001), class = "opengwasr_plink_settings_required")
  dat <- suppressWarnings(extract_instruments(a_id, src = src, clump = 0, p1 = 5e-4))
  expect_error(clump_data(dat, src = src), class = "opengwasr_plink_settings_required")
})

test_that("extract_instruments() on a Local Source clumps with its PLINK Reference at the r2 and kb given", {
  skip_if_no_local_plink()
  src <- example_local(plink = TRUE)
  got <- suppressWarnings(expect_plink_warning(
    suppressMessages(extract_instruments(a_id, src = src, p1 = 5e-4, r2 = 0.001, kb = 10000)),
    example_bfile()
  ))
  hits <- suppressMessages(suppressWarnings(opengwasr::og_tophits(
    src, a_id, threshold = 5e-4, limit = 10000, clump = TRUE, r2 = 0.001, kb = 10000
  )))
  expect_gt(nrow(got), 0)
  expect_setequal(got$SNP, hits$cpra)
  expect_equal(unique(got$clump_r2.exposure), 0.001)
  expect_equal(unique(got$clump_kb.exposure), 10000)
  expect_equal(unique(got$clump_ld.exposure), unique(hits$clump_ld))
})

test_that("clump_data() on a Local Source clumps with its PLINK Reference, as og_clump() does, from a CPRA SNP and its rsid", {
  skip_if_no_local_plink()
  src <- example_local(plink = TRUE)
  dat <- suppressWarnings(extract_instruments(a_id, src = src, clump = 0, p1 = 5e-4))
  got <- suppressWarnings(expect_plink_warning(
    suppressMessages(clump_data(dat, clump_r2 = 0.001, clump_kb = 10000, src = src)),
    example_bfile()
  ))
  hits <- suppressWarnings(opengwasr::og_tophits(src, a_id, threshold = 5e-4, limit = 10000, clump = FALSE))
  leads <- suppressMessages(opengwasr::og_clump(src, hits, r2 = 0.001, kb = 10000))
  expect_setequal(got$SNP, leads$cpra)
  expect_equal(unique(got$clump_r2.exposure), 0.001)
  # `pop` names an LD resource on the API, so TwoSampleMR refuses it on a Local Source.
  expect_error(
    clump_data(dat, clump_r2 = 0.001, clump_kb = 10000, pop = "EUR", src = src),
    class = "twosamplemr_pop_local"
  )
})

test_that("clump_data(bfile =) clumps the user's own rsID data with PLINK, at TwoSampleMR's 0.001 and 10,000", {
  skip_if_no_local_plink()
  src <- example_local(plink = TRUE)
  hits <- suppressWarnings(opengwasr::og_tophits(src, a_id, threshold = 5e-4, limit = 10000, clump = FALSE))
  own <- data.frame(
    SNP = hits$rsid, beta.exposure = hits$beta, se.exposure = hits$se, pval.exposure = hits$pval,
    effect_allele.exposure = hits$alt, other_allele.exposure = hits$ref, id.exposure = "mine",
    stringsAsFactors = FALSE
  )
  own <- own[!is.na(own$SNP), ]
  got <- suppressWarnings(expect_plink_warning(
    suppressMessages(clump_data(own, bfile = example_bfile())),
    example_bfile()
  ))
  expect_equal(unique(got$clump_r2.exposure), 0.001)
  expect_equal(unique(got$clump_kb.exposure), 10000)
  expect_true(all(got$SNP %in% own$SNP))
})

# --- LD matrix ------------------------------------------------------------------------------------

test_that("ld_matrix() on a Local Source reads its PLINK Reference by default; an LD resource name is refused", {
  skip_if_no_local_plink()
  src <- example_local(plink = TRUE)
  snps <- c("rs10020", "rs10042", "rs5000")
  got <- expect_plink_warning(suppressMessages(ld_matrix(snps, src = src)), example_bfile())
  want <- unclass(suppressMessages(opengwasr::og_ld_matrix(src, snps)))
  attr(want, "og_provenance") <- NULL
  expect_equal(got, want)
  expect_match(rownames(got), "^rs[0-9]+_[ACGT]+_[ACGT]+$")
  expect_error(ld_matrix(snps, pop = "EUR", src = src), class = "twosamplemr_pop_local")
})

# --- Multivariable ---------------------------------------------------------------------------------

test_that("mv_extract_exposures() on a Local Source clumps with its PLINK Reference and returns CPRA SNPs", {
  skip_if_no_local_plink()
  src <- example_local(plink = TRUE)
  ids <- c(a_id, b_id)
  expect_error(mv_extract_exposures(ids, src = src), class = "opengwasr_plink_settings_required")
  got <- suppressWarnings(expect_plink_warning(
    suppressMessages(mv_extract_exposures(ids, pval_threshold = 5e-4, clump_r2 = 0.001, clump_kb = 10000, src = src)),
    example_bfile()
  ))
  expect_setequal(unique(got$id.exposure), ids)
  expect_true(all(grepl(cpra_regex, got$SNP)))
  expect_equal(nrow(got), length(ids) * length(unique(got$SNP)))
  expect_error(mv_extract_exposures(ids, src = example_local()), class = "opengwasr_ld_resource_required")
})

# --- Legacy ids and metadata ----------------------------------------------------------------------

test_that("a legacy id on a Local Source is refused by opengwasr, never translated through the API", {
  skip_if_no_local()
  src <- example_local()
  expect_error(extract_instruments("ukb-b-19953", src = src), class = "opengwasr_legacy_id_local")
  expect_error(extract_outcome_data("rs10020", "ebi-a-GCST003116", src = src), class = "opengwasr_legacy_id_local")
  e <- tryCatch(extract_instruments(2, src = src), error = identity)
  expect_s3_class(e, "opengwasr_legacy_id_local")
  expect_equal(e$ids, "ieu-a-2")
})

test_that("available_outcomes() and add_metadata() read a Local Source's Analyses", {
  skip_if_no_local()
  src <- example_local()
  ao <- available_outcomes(src = src)
  expect_setequal(ao$id, opengwasr::og_analyses(src)$id)
  expect_equal(ao$trait, ao$analysis_label)
  dat <- suppressWarnings(extract_instruments(a_id, src = src, clump = 0, p1 = 5e-4))
  dat <- suppressMessages(add_metadata(dat, src = src))
  expect_equal(unique(dat$effect_scale.exposure), "sd")
  expect_equal(unique(dat$units.exposure), "SD")
})
