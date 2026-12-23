# align_data() and harmonise_data()'s refusal of rsIDs against CPRAs (opengwas/opengwasr#68).

a_id <- "contract:a"
genome_path <- function() system.file("genome", "grch38.bytes", package = "opengwasr")

# SNVs of the example Store Release, as a user's file: chr and pos on GRCh38, alleles in the
# user's own coding. Rows 1-3 have the effect allele ALT; rows 4-6 REF (so need re-signing); row 7 has
# two alleles, neither of them REF (dropped); row 8 is ALT given in lower case.
user_table <- function() {
  v <- example_variants()
  v <- v[!is.na(v$rsid) & nchar(v$ref) == 1 & nchar(v$alt) == 1, ][1:8, ]
  not_ref <- function(i) setdiff(c("A", "C", "G", "T"), v$ref[i])
  data.frame(
    rsid = v$rsid,
    cpra = v$cpra,
    chr = v[[1]],
    pos = as.integer(v$position),
    ea = c(v$alt[1:3], v$ref[4:6], not_ref(7)[1], tolower(v$alt[8])),
    oa = c(v$ref[1:3], v$alt[4:6], not_ref(7)[2], v$ref[8]),
    beta = c(0.1, -0.2, 0.3, 0.4, -0.5, 0.6, 0.7, 0.8),
    se = 0.05,
    eaf = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8),
    pval = 1e-8,
    stringsAsFactors = FALSE
  )
}

format_user <- function(x = user_table(), type = "exposure", snp = "rsid") {
  suppressMessages(format_data(
    x, type = type, snp_col = snp, effect_allele_col = "ea", other_allele_col = "oa",
    chr_col = "chr", pos_col = "pos"
  ))
}

# Recorded answers of ogquery's alignment of user_table(), standing in for the API: the Data API's
# fake `/align` is internal to opengwasr's tests, so TwoSampleMR's tests replace og_cpra() at the
# boundary, as for the other opengwasr calls, and check what it was asked.
real_og_cpra <- opengwasr::og_cpra
local_api_cpra <- function(env = parent.frame()) {
  state <- new.env()
  testthat::local_mocked_bindings(
    og_cpra = function(data, chr = "chr", pos = "pos", a1 = "a1", a2 = "a2", ref = NULL, genome = NULL) {
      state$genome <- genome
      state$data <- data
      state$call <- "og_cpra"
      real_og_cpra(data, genome = genome_path())
    },
    .package = "opengwasr",
    .env = env
  )
  state
}

test_that("align_data() offline: CPRA SNP, rsid moved, ALT effects, unaligned rows dropped with counts", {
  skip_if_no_local()
  x <- user_table()
  dat <- format_user(x)
  expect_true(all(dat$SNP == tolower(dat$SNP)))
  expect_message(got <- align_data(dat, genome = genome_path()), "1 of 8 rows could not be aligned")
  expect_equal(nrow(got), 7)
  expect_equal(got$SNP, x$cpra[-7])
  expect_equal(got$rsid.exposure, x$rsid[-7])
  v <- example_variants()
  alt <- v$alt[match(got$SNP, v$cpra)]
  ref <- v$ref[match(got$SNP, v$cpra)]
  expect_equal(got$effect_allele.exposure, alt)
  expect_equal(got$other_allele.exposure, ref)
  flipped <- c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, FALSE)
  b <- x$beta[-7]
  e <- x$eaf[-7]
  expect_equal(got$beta.exposure, ifelse(flipped, -b, b))
  expect_equal(got$eaf.exposure, ifelse(flipped, 1 - e, e))
  # nothing else moves
  expect_equal(got$se.exposure, x$se[-7])
  expect_equal(got$chr.exposure, dat$chr.exposure[-7])
})

test_that("align_data() counts the dropped rows by status in its message", {
  skip_if_no_local()
  dat <- format_user()
  msgs <- testthat::capture_messages(align_data(dat, genome = genome_path()))
  expect_match(msgs, "allele_not_reference", all = FALSE)
  expect_match(msgs, "dropped", all = FALSE)
})

test_that("align_data() takes outcome data", {
  skip_if_no_local()
  x <- user_table()
  dat <- format_user(x, type = "outcome")
  got <- suppressMessages(align_data(dat, genome = genome_path()))
  expect_equal(got$SNP, x$cpra[-7])
  expect_equal(got$rsid.outcome, x$rsid[-7])
  expect_equal(got$beta.outcome, ifelse(c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, FALSE), -x$beta[-7], x$beta[-7]))
  expect_false("rsid.exposure" %in% names(got))
})

test_that("align_data() through the API default sends no genome, and gives the same answer", {
  skip_if_no_local()
  state <- local_api_cpra()
  dat <- format_user()
  got <- suppressMessages(align_data(dat))
  expect_null(state$genome)
  expect_equal(state$call, "og_cpra")
  expect_equal(names(state$data), c("chr", "pos", "a1", "a2"))
  expect_equal(got, suppressMessages(align_data(dat, genome = genome_path())))
})

test_that("align_data() sets a CPRA SNP that format_data() lower-cased to canonical, keeping rsid NA", {
  skip_if_no_local()
  x <- user_table()
  dat <- format_user(x, snp = "cpra")
  expect_equal(dat$SNP, tolower(x$cpra))
  got <- suppressMessages(align_data(dat, genome = genome_path()))
  expect_equal(got$SNP, x$cpra[-7])
  expect_true(all(is.na(got$rsid.exposure)))
})

test_that("align_data() refuses data without chr and pos, naming them", {
  dat <- suppressMessages(format_data(
    user_table()[, c("rsid", "ea", "oa", "beta", "se", "eaf", "pval")],
    snp_col = "rsid", effect_allele_col = "ea", other_allele_col = "oa"
  ))
  expect_error(align_data(dat), "`chr.exposure` and `pos.exposure`")
  dat$chr.exposure <- "1"
  expect_error(align_data(dat), "`pos.exposure`")
  expect_error(align_data(data.frame(SNP = "a")), "exposure data")
  expect_error(align_data("a"), "data frame")
})

test_that("an aligned exposure is harmonised as action 1 against opengwasr's outcome, in auto", {
  skip_if_no_local()
  x <- user_table()
  exp_dat <- suppressMessages(align_data(format_user(x), genome = genome_path()))
  out_dat <- suppressMessages(extract_outcome_data(exp_dat$SNP, a_id, src = example_local()))
  expect_true(all(c("rsid.exposure", "rsid.outcome") %in% c(names(exp_dat), names(out_dat))))
  dat <- suppressMessages(harmonise_data(exp_dat, out_dat))
  msgs <- testthat::capture_messages(harmonise_data(exp_dat, out_dat))
  expect_false(any(grepl("Frequency-based", msgs)))
  expect_gt(nrow(dat), 0)
  expect_true(all(dat$action == 1))
  expect_equal(sort(dat$SNP), sort(intersect(exp_dat$SNP, out_dat$SNP)))
  expect_true(all(dat$effect_allele.exposure == dat$effect_allele.outcome))
})

test_that("the full workflow: read_exposure_data(), align_data(), extract_outcome_data(), harmonise_data()", {
  skip_if_no_local()
  x <- user_table()
  path <- withr::local_tempfile(fileext = ".txt")
  utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
  exp_dat <- suppressMessages(read_exposure_data(
    path, sep = "\t", snp_col = "rsid", beta_col = "beta", se_col = "se", eaf_col = "eaf",
    effect_allele_col = "ea", other_allele_col = "oa", pval_col = "pval", chr_col = "chr", pos_col = "pos",
    clump = FALSE
  ))
  exp_dat <- suppressMessages(align_data(exp_dat, genome = genome_path()))
  out_dat <- suppressMessages(extract_outcome_data(exp_dat$SNP, a_id, src = example_local()))
  dat <- suppressMessages(harmonise_data(exp_dat, out_dat))
  expect_gt(nrow(dat), 0)
  expect_true(all(dat$action == 1))
  expect_true(all(dat$mr_keep))
  # the effect of each row is the exposure's, for ALT
  want <- ifelse(c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE, FALSE), -x$beta[-7], x$beta[-7])
  expect_equal(dat$beta.exposure, want[match(dat$SNP, x$cpra[-7])])
  res <- suppressMessages(suppressWarnings(mr(dat, method_list = "mr_ivw")))
  expect_gt(nrow(res), 0)
})

test_that("harmonise_data() refuses rsIDs against CPRAs, by class, naming align_data()", {
  skip_if_no_local()
  x <- user_table()
  rs_exp <- format_user(x)
  cpra_out <- suppressMessages(extract_outcome_data(x$cpra, a_id, src = example_local()))
  e <- expect_error(harmonise_data(rs_exp, cpra_out), class = "twosamplemr_snp_mismatch")
  expect_match(conditionMessage(e), "align_data()", fixed = TRUE)
  expect_match(conditionMessage(e), "rsIDs")
  # the other way round
  cpra_exp <- suppressMessages(align_data(rs_exp, genome = genome_path()))
  rs_out <- cpra_out
  rs_out$SNP <- rs_out$rsid.outcome
  rs_out <- rs_out[!is.na(rs_out$SNP), ]
  expect_error(harmonise_data(cpra_exp, rs_out), class = "twosamplemr_snp_mismatch")
})

test_that("harmonise_data() refuses a CPRA that format_data() lower-cased, and says so", {
  skip_if_no_local()
  x <- user_table()
  lower <- format_user(x, snp = "cpra")
  cpra_out <- suppressMessages(extract_outcome_data(x$cpra, a_id, src = example_local()))
  e <- expect_error(harmonise_data(lower, cpra_out), class = "twosamplemr_snp_mismatch")
  expect_match(conditionMessage(e), "lower-cases", fixed = TRUE)
  expect_match(conditionMessage(e), "align_data()", fixed = TRUE)
  # both lower case is the same naming, and joins as before
  cpra_out$SNP <- tolower(cpra_out$SNP)
  expect_no_error(suppressMessages(harmonise_data(lower, cpra_out)))
})
