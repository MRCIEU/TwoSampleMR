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

# --- Two CPRAs sharing one rsID in PLINK LD --------------------------------------------------------------

test_that("a PLINK LD request leaves out rows whose rsID is shared by several CPRAs, with a warning, in either order", {
  skip_if_no_local_plink()
  src <- example_local(plink = TRUE)
  x <- suppressWarnings(extract_instruments("contract:a", src = src, clump = 0, p1 = 5e-4))
  x <- x[x$rsid.exposure %in% c("rs5000", "rs10020", "rs10042") & !is.na(x$rsid.exposure), ]
  shared <- x[x$rsid.exposure == "rs5000", ][1, ]
  shared$SNP <- "1:660561:T:C"
  shared$effect_allele.exposure <- "C"
  x <- rbind(x[x$rsid.exposure != "rs5000" | x$SNP == "1:660561:T:A", ], shared)
  x$beta.outcome <- 0.1
  x$se.outcome <- 0.01
  x$outcome <- "o"
  run <- function(d) {
    warned <- character()
    out <- withCallingHandlers(
      suppressMessages(ld_for_mr_input(d, pop = NULL, bfile = NULL, plink_bin = NULL, src = src)),
      warning = function(w) {
        warned <<- c(warned, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    expect_match(warned, "opengwasr#87", all = FALSE)
    expect_match(warned, "1:660561:T:A", all = FALSE)
    out
  }
  one <- run(x)
  two <- run(x[rev(seq_len(nrow(x))), ])
  expect_false(any(c("1:660561:T:A", "1:660561:T:C") %in% one$x$SNP))
  expect_setequal(one$x$SNP, two$x$SNP)
  expect_equal(one$ld[sort(rownames(one$ld)), sort(colnames(one$ld))], two$ld[sort(rownames(two$ld)), sort(colnames(two$ld))])
})

# --- rsIDs on an LD-only Source --------------------------------------------------------------------------

test_that("clump_data() on an LD-only Source passes the rsIDs there are, and opengwasr leaves out the rest", {
  skip_if_no_local_plink()
  src <- example_local(plink = TRUE)
  dat <- suppressWarnings(extract_instruments("contract:a", src = src, clump = 0, p1 = 5e-4))
  expect_equal(nrow(dat), 9)
  expect_true(anyNA(dat$rsid.exposure))
  ld_only <- opengwasr::og_local(bfile = example_bfile())
  got <- suppressWarnings(suppressMessages(
    clump_data(dat, clump_r2 = 0.5, clump_kb = 5, src = ld_only)
  ))
  via_bfile <- suppressWarnings(suppressMessages(
    clump_data(dat, clump_r2 = 0.5, clump_kb = 5, bfile = example_bfile())
  ))
  expect_gt(nrow(got), 0)
  expect_setequal(got$SNP, via_bfile$SNP)
})

# --- Empty input -----------------------------------------------------------------------------------------

test_that("clump_data() returns an empty, correctly shaped result when clump_p1 removes every row, or none resolves", {
  skip_if_no_local()
  src <- example_local()
  dat <- suppressWarnings(extract_instruments("contract:a", src = src, clump = 0, p1 = 5e-4))
  shape <- c(names(dat), paste0(c("clump_ld", "clump_ld_choice", "clump_r2", "clump_kb"), ".exposure"))
  # No LD resource: opengwasr would refuse, so reaching it would be an error.
  none <- suppressMessages(clump_data(dat, clump_p1 = 1e-300, src = src))
  expect_equal(nrow(none), 0)
  expect_equal(names(none), shape)
  dat$SNP <- paste0("rs99999", seq_len(nrow(dat)))
  dat$rsid.exposure <- NA_character_
  dat$chr.exposure <- NA
  none <- suppressWarnings(suppressMessages(clump_data(dat, src = src)))
  expect_equal(nrow(none), 0)
  expect_equal(names(none), shape)
})

# --- ld_matrix() argument order --------------------------------------------------------------------------

test_that("ld_matrix() keeps its positional arguments: fill comes after src", {
  skip_if_no_local_plink()
  src <- example_local(plink = TRUE)
  snps <- c("rs10020", "rs10042", "rs5000")
  got <- suppressMessages(expect_plink_warning(
    ld_matrix(snps, TRUE, NULL, NULL, NULL, FALSE, src),
    example_bfile()
  ))
  expect_equal(dim(got), c(3, 3))
  expect_equal(names(formals(ld_matrix)), c("snps", "with_alleles", "pop", "bfile", "plink_bin", "fill_below_t_far", "src", "fill"))
})

# --- Empty labels in harmonise_ld_dat() -------------------------------------------------------------------

test_that("harmonise_ld_dat() returns NULL with its message when no label aligns", {
  x <- data.frame(
    SNP = "rs10020", effect_allele.exposure = "G", other_allele.exposure = "A", stringsAsFactors = FALSE
  )
  ld <- matrix(1, 1, 1, dimnames = list("rs10042_C_T", "rs10042_C_T"))
  expect_message(out <- harmonise_ld_dat(x, ld), "none of the SNPs could be aligned")
  expect_null(out)
})

# --- Round 3: action = NULL ("auto") ---------------------------------------------------------------------

test_that("the default action is auto: 1 for CPRA-aligned rows, with no strand inference", {
  skip_if_no_local()
  d <- palindrome_dat(example_local())
  expect_null(formals(harmonise_data)$action)
  h <- suppressMessages(harmonise_data(d$exposure, d$outcome))
  expect_equal(h$action, 1)
  expect_equal(h$beta.outcome, d$outcome$beta.outcome)
  wald <- suppressMessages(mr(h, method_list = "mr_wald_ratio"))
  expect_equal(wald$b, d$outcome$beta.outcome / d$exposure$beta.exposure)
  expect_no_match(capture_messages(harmonise_data(d$exposure, d$outcome)), "frequency-based", all = FALSE)
})

test_that("an explicit action applies to opengwasr rows too", {
  skip_if_no_local()
  d <- palindrome_dat(example_local())
  h2 <- suppressMessages(harmonise_data(d$exposure, d$outcome, action = 2))
  expect_equal(h2$action, 2)
  expect_equal(h2$beta.outcome, -d$outcome$beta.outcome)
  h3 <- suppressMessages(harmonise_data(d$exposure, d$outcome, action = 3))
  expect_equal(h3$action, 3)
  expect_false(h3$mr_keep)
})

test_that("user data without the marker is handled as action 2, with one message", {
  skip_if_no_local()
  d <- palindrome_dat(example_local())
  d$exposure$rsid.exposure <- NULL
  d$outcome$rsid.outcome <- NULL
  msgs <- capture_messages(h <- harmonise_data(d$exposure, d$outcome))
  expect_equal(h$action, 2)
  expect_equal(h$beta.outcome, -d$outcome$beta.outcome)
  expect_equal(sum(grepl("frequency-based strand inference was used for 1 row", msgs, ignore.case = TRUE)), 1)
  expect_match(paste(msgs, collapse = ""), "align_data")
})

test_that("a mixed data frame gets a per-row action", {
  skip_if_no_local()
  d <- palindrome_dat(example_local())
  user <- d$exposure
  user$SNP <- "rs123"
  user$rsid.exposure <- NA
  user_out <- d$outcome
  user_out$SNP <- "rs123"
  user_out$rsid.outcome <- NA
  exposure <- rbind(d$exposure, user)
  outcome <- rbind(d$outcome, user_out)
  h <- suppressMessages(harmonise_data(exposure, outcome))
  h <- h[order(h$SNP), ]
  expect_equal(h$action[h$SNP == "1:720121:T:A"], 1)
  expect_equal(h$action[h$SNP == "rs123"], 2)
  expect_equal(h$beta.outcome[h$SNP == "1:720121:T:A"], d$outcome$beta.outcome)
  expect_equal(h$beta.outcome[h$SNP == "rs123"], -d$outcome$beta.outcome)
})
