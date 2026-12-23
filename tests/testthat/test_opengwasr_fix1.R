# Review fixes of #67, round 1: real opengwasr Sources over the bundled 0.4.0 release, no mocks of its
# internals (a spy that calls the real function is used where a test counts what is asked).

# --- 1. convert_outcome_to_exposure() matches by Analysis and SNP --------------------------------------

test_that("convert_outcome_to_exposure() carries r2_pred by Analysis and SNP, not by SNP alone", {
  skip_if_no_local()
  src <- example_local()
  out <- suppressMessages(extract_outcome_data(some_cpras(), c("contract:a", "contract:b"), src = src))
  exp <- convert_outcome_to_exposure(out)
  key <- paste(exp$id.exposure, exp$SNP)
  at <- match(key, paste(out$id.outcome, out$SNP))
  expect_false(anyNA(at))
  expect_equal(exp$r2_pred.exposure, out$r2_pred.outcome[at])
  expect_equal(exp$effective_n.exposure, out$effective_n.outcome[at])
  expect_equal(exp$rsid.exposure, out$rsid.outcome[at])
  # The reviewers' row: imputed in contract:b, observed in contract:a.
  row <- exp[exp$SNP == "1:630031:C:A" & exp$id.exposure == "contract:b", ]
  expect_equal(nrow(row), 1)
  expect_false(is.na(row$r2_pred.exposure))
})

# --- 2. mv_extract_exposures() carries rsid, r2_pred and effective_n -----------------------------------

test_that("mv_extract_exposures() carries rsid, r2_pred and effective_n of each exposure's Associations", {
  skip_if_no_local_plink()
  src <- example_local(plink = TRUE)
  ids <- c("contract:a", "contract:b")
  got <- suppressWarnings(expect_plink_warning(
    suppressMessages(mv_extract_exposures(ids, pval_threshold = 5e-4, clump_r2 = 0.001, clump_kb = 10000, src = src)),
    example_bfile()
  ))
  for (column in c("rsid.exposure", "r2_pred.exposure", "effective_n.exposure")) {
    expect_true(column %in% names(got), info = column)
  }
  assoc <- suppressWarnings(opengwasr::og_associations(src, unique(got$SNP), ids))
  at <- match(paste(got$id.exposure, got$SNP), paste(assoc$id, assoc$cpra))
  expect_equal(got$r2_pred.exposure, assoc$r2_pred[at])
  expect_equal(got$effective_n.exposure, assoc$effective_n[at])
  expect_equal(got$rsid.exposure, assoc$rsid[at])
})

# --- 3. PLINK LD with CPRA-keyed data -------------------------------------------------------------------

test_that("dat_to_MRInput()'s LD matrix works on CPRA-keyed data from a PLINK Reference, with bfile or a Local Source", {
  skip_if_no_local_plink()
  src <- example_local(plink = TRUE)
  x <- suppressWarnings(extract_instruments("contract:a", src = src, clump = 0, p1 = 5e-4))
  x <- x[!is.na(x$rsid.exposure) & x$rsid.exposure %in% read_bim_rsids(), ]
  expect_gt(nrow(x), 1)
  x$beta.outcome <- 0.1
  x$se.outcome <- 0.01
  x$outcome <- "o"
  for (args in list(list(bfile = example_bfile(), src = NULL), list(bfile = NULL, src = src))) {
    out <- suppressWarnings(suppressMessages(
      ld_for_mr_input(x, pop = NULL, bfile = args$bfile, plink_bin = NULL, src = args$src)
    ))
    expect_false(is.null(out))
    expect_gt(nrow(out$x), 1)
    expect_true(all(out$x$SNP %in% x$SNP))
    expect_equal(rownames(out$ld), out$x$SNP)
  }
})

# --- 5. rsid only when it has real values ---------------------------------------------------------------

test_that("clump_data() on a GWAS-backed PLINK Source keeps CPRA-only rows: no all-NA rsid column is passed", {
  skip_if_no_local_plink()
  src <- example_local(plink = TRUE)
  dat <- suppressWarnings(extract_instruments("contract:a", src = src, clump = 0, p1 = 5e-4))
  dat$rsid.exposure <- NA_character_
  seen <- NULL
  spy <- function(src, data, ...) {
    seen <<- data
    real_og_clump(src, data, ...)
  }
  testthat::local_mocked_bindings(og_clump = spy, .package = "opengwasr")
  suppressWarnings(suppressMessages(clump_data(dat, clump_r2 = 0.001, clump_kb = 10000, src = src)))
  expect_false("rsid" %in% names(seen))
})

# --- 6, 7, 8. Resolving CPRAs ---------------------------------------------------------------------------

test_that("the key join resolves 20,000 rows against 20,000 candidates in well under a second", {
  n <- 20000
  rows <- data.frame(row = seq_len(n), key = paste0("rs", seq_len(n)), ea = "A", oa = "G", stringsAsFactors = FALSE)
  found <- data.frame(
    key = rep(paste0("rs", seq_len(n)), each = 2),
    cpra = c(rbind(paste0("1:", seq_len(n), ":G:A"), paste0("1:", seq_len(n), ":G:T"))),
    ref = "G", alt = c("A", "T"), stringsAsFactors = FALSE
  )
  elapsed <- system.time(got <- resolve_by_key(rows$key, rows$ea, rows$oa, found$key, found))[["elapsed"]]
  expect_equal(got, paste0("1:", seq_len(n), ":G:A"))
  expect_lt(elapsed, 1)
})

test_that("a row whose key names several CPRAs with the same alleles is ambiguous, and so is left NA", {
  found <- data.frame(key = c("rs1", "rs1"), cpra = c("1:5:G:A", "1:9:G:A"), ref = "G", alt = "A", stringsAsFactors = FALSE)
  expect_equal(resolve_by_key("rs1", "A", "G", found$key, found), NA_character_)
})

test_that("clump_data() resolves a merged rsID through opengwasr's alias, and only rows within clump_p1", {
  skip_if_no_local()
  src <- example_local()
  v <- example_variants()
  merged <- data.frame(
    SNP = c("rs90001", "rs10020", "rs10042"),
    effect_allele.exposure = NA_character_, other_allele.exposure = NA_character_,
    stringsAsFactors = FALSE
  )
  expect_equal(dat_cpras(merged, src, usable = c(TRUE, FALSE, FALSE)), c("1:629030:G:T", NA, NA))
  asked <- NULL
  real <- opengwasr::og_variants_rsid
  testthat::local_mocked_bindings(
    og_variants_rsid = function(src, rsids, ...) {
      asked <<- c(asked, rsids)
      real(src, rsids, ...)
    },
    .package = "opengwasr"
  )
  suppressMessages(dat_cpras(merged, src, usable = c(TRUE, FALSE, FALSE)))
  expect_equal(asked, "rs90001")
})

test_that("an empty position lookup leaves the rows out, with no error", {
  skip_if_no_local()
  src <- example_local()
  d <- data.frame(
    SNP = "not-a-variant", chr.exposure = "7", pos.exposure = 123456789L,
    effect_allele.exposure = "A", other_allele.exposure = "G", stringsAsFactors = FALSE
  )
  expect_equal(dat_cpras(d, src), NA_character_)
})

# --- 9. add_rsq() on output saved before effective_samplesize -------------------------------------------

test_that("add_rsq() fills effective_samplesize on data that already have rsq, so Steiger works on saved output", {
  d <- bmi_cad()
  h <- suppressMessages(harmonise_data(d$exp, d$out))
  h$units.exposure <- "SD"
  h$units.outcome <- "log odds"
  h$prevalence.outcome <- 0.1
  full <- suppressMessages(add_rsq(h))
  saved <- full[, setdiff(names(full), c("effective_samplesize.exposure", "effective_samplesize.outcome"))]
  expect_true(all(c("rsq.exposure", "rsq.outcome") %in% names(saved)))
  again <- suppressMessages(add_rsq(saved))
  expect_equal(again$effective_samplesize.exposure, full$effective_samplesize.exposure)
  expect_equal(again$effective_samplesize.outcome, full$effective_samplesize.outcome)
  expect_equal(again$rsq.exposure, saved$rsq.exposure)
  expect_no_error(suppressMessages(steiger_filtering(saved)))
})

# --- Round 2 -------------------------------------------------------------------------------------------

# --- Palindromes on ALT-signed data ---------------------------------------------------------------------

palindrome_dat <- function(src) {
  snp <- "1:720121:T:A"
  exposure <- convert_outcome_to_exposure(suppressMessages(extract_outcome_data(snp, "contract:a", src = src)))
  outcome <- suppressMessages(extract_outcome_data(snp, "contract:b", src = src))
  list(exposure = exposure, outcome = outcome)
}

test_that("default harmonisation leaves ALT-signed CPRA palindromes as they are, whatever their frequencies", {
  skip_if_no_local()
  src <- example_local()
  d <- palindrome_dat(src)
  # The reviewers' case: the same ALT on both sides, with frequencies either side of 0.5.
  expect_equal(d$exposure$effect_allele.exposure, d$outcome$effect_allele.outcome)
  expect_true((d$exposure$eaf.exposure - 0.5) * (d$outcome$eaf.outcome - 0.5) < 0)
  h <- suppressMessages(harmonise_data(d$exposure, d$outcome))
  expect_equal(h$beta.outcome, d$outcome$beta.outcome)
  expect_equal(h$eaf.outcome, d$outcome$eaf.outcome)
  expect_true(h$mr_keep)
  wald <- suppressMessages(mr(h, method_list = "mr_wald_ratio"))
  expect_equal(wald$b, d$outcome$beta.outcome / d$exposure$beta.exposure)
  # action = 3 still drops palindromes when asked to.
  h3 <- suppressMessages(harmonise_data(d$exposure, d$outcome, action = 3))
  expect_false(h3$mr_keep)
})

test_that("user data without opengwasr's markers keeps the frequency-based handling of palindromes", {
  skip_if_no_local()
  src <- example_local()
  d <- palindrome_dat(src)
  d$exposure$rsid.exposure <- NULL
  d$outcome$rsid.outcome <- NULL
  h <- suppressMessages(harmonise_data(d$exposure, d$outcome))
  expect_equal(h$beta.outcome, -d$outcome$beta.outcome)
})
