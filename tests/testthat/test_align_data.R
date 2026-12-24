# align_data() and harmonise_data()'s refusal of rsIDs against CPRAs (opengwas/opengwasr#68).

a_id <- "contract:a"

# The fake Data API is not in the built package (.Rbuildignore): its tests skip from a tarball.
if (!exists("local_fake_api")) {
  local_fake_api <- function(...) {
    skip("opengwasr's fake Data API is vendored in the repository only, not in the built package.")
  }
}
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


# --- Round 1 fixes --------------------------------------------------------------------------------

# Exposure or outcome data built directly (not through format_data(), which drops what we want to
# test): one row per element, `id` the id.<type>.
rows_data <- function(snp, chr, pos, ea, oa, beta = 0.1, eaf = 0.3, type = "exposure", id = "x", ...) {
  n <- length(snp)
  out <- data.frame(SNP = snp, stringsAsFactors = FALSE)
  out[[paste0("beta.", type)]] <- rep_len(beta, n)
  out[[paste0("se.", type)]] <- 0.05
  out[[paste0("eaf.", type)]] <- rep_len(eaf, n)
  out[[paste0("effect_allele.", type)]] <- ea
  out[[paste0("other_allele.", type)]] <- oa
  out[[paste0("chr.", type)]] <- chr
  out[[paste0("pos.", type)]] <- pos
  out[[paste0("id.", type)]] <- id
  out[[type]] <- "trait"
  extra <- list(...)
  for (nm in names(extra)) out[[paste0(nm, ".", type)]] <- extra[[nm]]
  out
}

test_that("the same variant under an rsID and under a CPRA keeps one row per exposure, the first", {
  skip_if_no_local()
  v <- example_variants()
  v <- v[!is.na(v$rsid) & nchar(v$ref) == 1 & nchar(v$alt) == 1, ][1:4, ]
  dat <- rows_data(
    snp = c(v$rsid[1], tolower(v$cpra[1]), v$rsid[2], v$rsid[3], v$rsid[4]),
    chr = v[[1]][c(1, 1, 2, 3, 4)], pos = as.integer(v$position[c(1, 1, 2, 3, 4)]),
    ea = v$alt[c(1, 1, 2, 3, 4)], oa = v$ref[c(1, 1, 2, 3, 4)],
    beta = c(0.1, 0.9, 0.2, 0.3, 0.4)
  )
  msgs <- testthat::capture_messages(got <- align_data(dat, genome = genome_path()))
  expect_equal(got$SNP, v$cpra)
  expect_equal(got$beta.exposure, c(0.1, 0.2, 0.3, 0.4))  # the first of the pair
  expect_equal(got$rsid.exposure, v$rsid)
  expect_match(msgs, "1 row.*same CPRA|duplicate", all = FALSE)
  # another exposure's row for the same variant is not a duplicate
  dat2 <- rbind(dat[1, ], transform(dat[1, ], id.exposure = "y"))
  expect_equal(nrow(suppressMessages(align_data(dat2, genome = genome_path()))), 2)
  # the workflow: three instruments, not four
  out <- suppressMessages(extract_outcome_data(got$SNP[1:3], a_id, src = example_local()))
  one <- suppressMessages(align_data(dat[1:4, ], genome = genome_path()))
  expect_equal(nrow(suppressMessages(harmonise_data(one, out))), 3)
})

test_that("an outcome's duplicates are dropped within its id.outcome", {
  skip_if_no_local()
  v <- example_variants()
  v <- v[!is.na(v$rsid) & nchar(v$ref) == 1 & nchar(v$alt) == 1, ][1:2, ]
  dat <- rows_data(c(v$rsid[1], v$rsid[1], v$rsid[2]), v[[1]][c(1, 1, 2)], as.integer(v$position[c(1, 1, 2)]),
                   v$alt[c(1, 1, 2)], v$ref[c(1, 1, 2)], type = "outcome")
  expect_equal(nrow(suppressMessages(align_data(dat, genome = genome_path()))), 2)
})

test_that("harmonise_data() refuses on a naming mismatch only when nothing joins", {
  skip_if_no_local()
  v <- example_variants()
  v <- v[!is.na(v$rsid) & nchar(v$ref) == 1 & nchar(v$alt) == 1, ][1:3, ]
  out <- suppressMessages(extract_outcome_data(v$cpra, a_id, src = example_local()))
  mk <- function(snp) rows_data(snp, "1", 1L, v$alt, v$ref, beta = c(0.1, 0.2, 0.3), eaf = 0.3)
  # one aligned row among rsIDs: its exact match harmonises
  mixed <- mk(c(v$cpra[1], v$rsid[2], v$rsid[3]))
  got <- suppressMessages(harmonise_data(mixed, out))
  expect_equal(got$SNP, v$cpra[1])
  # everything rsID against everything CPRA: nothing joins, and it says why
  expect_error(harmonise_data(mk(v$rsid), out), class = "twosamplemr_snp_mismatch")
  # coordinate keys and custom labels are neither: no refusal, no rows, as at base
  for (label in list(c("1:600001", "1:600251", "1:601002"), c("a", "b", "c"))) {
    expect_no_error(got <- suppressMessages(harmonise_data(mk(label), out)))
    expect_equal(nrow(got), 0)
  }
  # two rsID-keyed tables are unchanged
  rs_out <- out
  rs_out$SNP <- rs_out$rsid.outcome
  rs_out <- rs_out[!is.na(rs_out$SNP), ]
  got <- suppressMessages(harmonise_data(mk(v$rsid), rs_out))
  expect_gt(nrow(got), 0)
})

test_that("indels already keyed by CPRA keep their declared REF", {
  skip_if_no_local()
  v <- example_variants()
  v <- v[v$cpra %in% c("1:612513:T:TGATCGATCGAA", "1:630531:C:CGATCGATCGATA", "1:651552:A:AGATCGATCGATCG", "1:690591:CATG:C"), ]
  expect_equal(nrow(v), 4)
  x <- data.frame(snp = v$cpra, beta = 0.1, se = 0.05, eaf = 0.3, ea = v$alt, oa = v$ref, chr = v[[1]],
                  pos = as.integer(v$position), pval = 1e-8)
  dat <- suppressMessages(format_data(x, snp_col = "snp", beta_col = "beta", se_col = "se", eaf_col = "eaf",
                                     effect_allele_col = "ea", other_allele_col = "oa", chr_col = "chr", pos_col = "pos"))
  expect_equal(nrow(dat), 4)
  got <- align_data(dat, genome = genome_path())
  expect_equal(sort(got$SNP), sort(v$cpra))
  out <- suppressMessages(extract_outcome_data(got$SNP, a_id, src = example_local()))
  expect_equal(nrow(suppressMessages(harmonise_data(got, out))), 4)
})

test_that("z follows beta when a REF-coded row is re-signed", {
  skip_if_no_local()
  v <- example_variants()
  v <- v[!is.na(v$rsid) & nchar(v$ref) == 1 & nchar(v$alt) == 1, ][1:2, ]
  dat <- rows_data(v$rsid, v[[1]], as.integer(v$position), c(v$alt[1], v$ref[2]), c(v$ref[1], v$alt[2]),
                   beta = 0.1, z = 2)
  got <- suppressMessages(align_data(dat, genome = genome_path()))
  expect_equal(got$beta.exposure, c(0.1, -0.1))
  expect_equal(got$z.exposure, c(2, -2))
  out <- rows_data(v$rsid, v[[1]], as.integer(v$position), c(v$alt[1], v$ref[2]), c(v$ref[1], v$alt[2]),
                   beta = 0.1, z = 2, type = "outcome")
  got <- suppressMessages(align_data(out, genome = genome_path()))
  expect_equal(got$z.outcome, c(2, -2))
})

test_that("rows missing chr, pos or an allele: dropped and counted, on a Byte Genome by status", {
  skip_if_no_local()
  v <- example_variants()
  v <- v[!is.na(v$rsid) & nchar(v$ref) == 1 & nchar(v$alt) == 1, ][1:4, ]
  dat <- rows_data(v$rsid, v[[1]], as.integer(v$position), v$alt, v$ref)
  dat$pos.exposure[2] <- NA
  dat$other_allele.exposure[3] <- NA
  msgs <- testthat::capture_messages(got <- align_data(dat, genome = genome_path()))
  expect_equal(got$SNP, v$cpra[c(1, 4)])
  expect_match(msgs, "2 of 4 rows could not be aligned", all = FALSE)
  expect_match(msgs, "position_missing", all = FALSE)
  expect_match(msgs, "invalid_allele", all = FALSE)
})

# --- Through opengwasr's fake Data API (vendored in fixtures/opengwasr-fake), nothing mocked -------

# The fake answers opengwasr's recorded align table: rows 1 and 3 align (the second needs
# re-signing), 6 is an allele_not_reference and 8 is off_sequence.
fake_rows <- function(type = "exposure", extra = NULL) {
  t <- fake_align_rows()$table
  t <- t[c(1, 3, 6, 8), ]
  d <- rows_data(paste0("rs", 1:4), t$chr, t$pos, t$a1, t$a2, beta = t$beta, eaf = t$eaf, type = type)
  d
}

test_that("align_data() through the fake /api/align: kept, flipped and dropped rows, exposure", {
  fake <- local_fake_api()
  want <- fake_align_rows()$expected[c(1, 3), ]
  dat <- fake_rows("exposure")
  msgs <- testthat::capture_messages(got <- with_fake_api(fake, align_data(dat)))
  expect_equal(got$SNP, want$cpra)
  expect_equal(got$rsid.exposure, c("rs1", "rs2"))
  expect_equal(got$effect_allele.exposure, want$alt)
  expect_equal(got$other_allele.exposure, want$ref)
  expect_equal(got$beta.exposure, c(0.45, 0.12))      # row 3 was REF-coded: -(-0.12)
  expect_equal(got$eaf.exposure, c(0.66, 1 - 0.86))
  expect_match(msgs, "2 of 4 rows could not be aligned", all = FALSE)
  expect_match(msgs, "allele_not_reference", all = FALSE)
  expect_match(msgs, "off_sequence", all = FALSE)
})

test_that("align_data() through the fake /api/align: outcome data", {
  fake <- local_fake_api()
  want <- fake_align_rows()$expected[c(1, 3), ]
  got <- suppressMessages(with_fake_api(fake, align_data(fake_rows("outcome"))))
  expect_equal(got$SNP, want$cpra)
  expect_equal(got$rsid.outcome, c("rs1", "rs2"))
  expect_equal(got$beta.outcome, c(0.45, 0.12))
})

test_that("on the API path rows missing chr, pos or an allele are set aside and counted, naming the cause", {
  fake <- local_fake_api()
  dat <- fake_rows("exposure")
  dat$pos.exposure[3] <- NA
  dat$other_allele.exposure[4] <- NA
  extra <- dat[1, ]
  extra$chr.exposure <- NA
  extra$SNP <- "rs9"
  dat <- rbind(dat, extra)
  msgs <- testthat::capture_messages(got <- with_fake_api(fake, align_data(dat)))
  expect_equal(nrow(got), 2)
  expect_match(msgs, "3 of 5 rows could not be aligned", all = FALSE)
  expect_match(msgs, "3 missing a required field; the Data API refuses them (ogdb-api#312)", fixed = TRUE, all = FALSE)
  # outcome data too
  dat <- fake_rows("outcome")
  dat$other_allele.outcome[2] <- NA
  got <- suppressMessages(with_fake_api(fake, align_data(dat)))
  expect_equal(nrow(got), 1)
})

# --- Round 2 --------------------------------------------------------------------------------------

test_that("the alleles are og_cpra()'s ALT and REF: a padded indel is normalised, offline and through the fake API", {
  skip_if_no_local()
  # 1:690590:GCATG:GC, padded, is 1:690591:CATG:C
  dat <- rows_data("1:690590:GCATG:GC", "1", 690590L, "GC", "GCATG")
  got <- suppressMessages(align_data(dat, genome = genome_path()))
  expect_equal(got$SNP, "1:690591:CATG:C")
  expect_equal(got$effect_allele.exposure, "C")
  expect_equal(got$other_allele.exposure, "CATG")
  expect_equal(got$beta.exposure, 0.1)
  # the dense_c workflow keeps the instrument, harmonised as action 1
  v <- example_variants()
  snv <- v[v$cpra == "1:612513:T:TGATCGATCGAA" | v$cpra == "1:601002:G:C" | v$cpra == "1:600001:T:A", ]
  two <- rbind(
    rows_data(snv$cpra, snv[[1]], as.integer(snv$position), snv$alt, snv$ref),
    dat
  )
  exp_dat <- suppressMessages(align_data(two, genome = genome_path()))
  expect_equal(nrow(exp_dat), 4)
  out <- suppressMessages(extract_outcome_data(exp_dat$SNP, a_id, src = example_local()))
  dd <- suppressMessages(harmonise_data(exp_dat, out))
  expect_equal(nrow(dd), 4)
  expect_true(all(dd$action == 1))
})

test_that("the alleles are og_cpra()'s ALT and REF through the fake API too", {
  dat <- rows_data("1:690590:GCATG:GC", "1", 690590L, "GC", "GCATG")
  fake <- local_fake_api()
  got <- suppressMessages(with_fake_api(fake, align_data(dat)))
  expect_equal(got$SNP, "1:690591:CATG:C")
  expect_equal(got$effect_allele.exposure, "C")
  expect_equal(got$other_allele.exposure, "CATG")
})

test_that("only an rsID goes into rsid.*: coordinate-keyed data are clumped and matched to LD", {
  skip_if_no_local_plink()
  src <- example_local(plink = TRUE)
  dat <- rows_data(c("1:619020", "1:640041"), "1", c(619020L, 640041L), c("G", "C"), c("A", "T"),
                   beta = c(0.2, 0.3), pval = 1e-8)
  got <- suppressMessages(align_data(dat, genome = genome_path()))
  expect_equal(got$SNP, c("1:619020:A:G", "1:640041:T:C"))
  expect_true(all(is.na(got$rsid.exposure)))
  rs <- rows_data(c("rs10020", "rs10042"), "1", c(619020L, 640041L), c("G", "C"), c("A", "T"), pval = 1e-8)
  expect_equal(suppressMessages(align_data(rs, genome = genome_path()))$rsid.exposure, c("rs10020", "rs10042"))
  kept <- suppressWarnings(suppressMessages(clump_data(got, clump_r2 = 0.999, clump_kb = 10, src = src)))
  expect_equal(kept$SNP, got$SNP)
  m <- diag(2)
  dimnames(m) <- list(got$SNP, got$SNP)
  out <- harmonise_ld_dat(got, m)
  expect_equal(nrow(out$x), 2)
})

test_that("CPRAs that differ only in case, after an empty join, are the lower-casing mismatch", {
  skip_if_no_local()
  v <- example_variants()
  out <- suppressMessages(extract_outcome_data(c("1:601002:G:C", "1:600001:T:A"), a_id, src = example_local()))
  mixed <- rows_data(c("rs10000", "1:601002:g:c"), "1", 1L, c("A", "C"), c("T", "G"))
  e <- expect_error(harmonise_data(mixed, out), class = "twosamplemr_snp_mismatch")
  expect_match(conditionMessage(e), "lower-cases", fixed = TRUE)
  # mostly rsIDs on that side, a lower-cased CPRA among them
  mixed2 <- rows_data(c("rs10000", "rs1", "1:601002:g:c"), "1", 1L, c("A", "C", "C"), c("T", "G", "G"))
  expect_error(harmonise_data(mixed2, out), class = "twosamplemr_snp_mismatch")
})

test_that("z is made numeric before the flip: sentinels are NA, with one warning for the unparsable", {
  skip_if_no_local()
  v <- example_variants()
  v <- v[!is.na(v$rsid) & nchar(v$ref) == 1 & nchar(v$alt) == 1, ][1:3, ]
  x <- data.frame(rsid = v$rsid, chr = v[[1]], pos = as.integer(v$position), ea = c(v$ref[1], v$alt[2], v$ref[3]),
                  oa = c(v$alt[1], v$ref[2], v$alt[3]), beta = 0.1, se = 0.05, eaf = 0.3, pval = 1e-8,
                  z = c(".", "2", "-12"), stringsAsFactors = FALSE)
  path <- withr::local_tempfile(fileext = ".txt")
  utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
  dat <- suppressMessages(format_data(
    utils::read.delim(path, colClasses = c(z = "character")), snp_col = "rsid", beta_col = "beta", se_col = "se",
    eaf_col = "eaf", effect_allele_col = "ea", other_allele_col = "oa", pval_col = "pval", z_col = "z",
    chr_col = "chr", pos_col = "pos"
  ))
  expect_true(is.character(dat$z.exposure))
  w <- testthat::capture_warnings(got <- suppressMessages(align_data(dat, genome = genome_path())))
  expect_equal(got$z.exposure, c(NA, 2, 12))
  expect_equal(sum(grepl("z.exposure", w, fixed = TRUE)), 0)  # "." is a sentinel: no warning
  dat$z.exposure[3] <- "abc"
  w <- testthat::capture_warnings(got <- suppressMessages(align_data(dat, genome = genome_path())))
  expect_equal(got$z.exposure, c(NA, 2, NA))
  expect_equal(sum(grepl("z.exposure", w, fixed = TRUE)), 1)
})
