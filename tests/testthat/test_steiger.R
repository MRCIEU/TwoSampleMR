context("steiger")

# dat <- make_dat("ieu-a-2", "ieu-a-7")
load(system.file("extdata", "test_commondata.RData", package = "TwoSampleMR"))

# all.equal() compares values below its tolerance (1.5e-8) on the absolute scale, so small
# p-values always look equal; compare steiger_pval as a ratio as well (expect_equal() ignores
# `scale`).
expect_same_steiger <- function(object, expected) {
  cols <- c("snp_r2.exposure", "snp_r2.outcome", "correct_causal_direction", "steiger_pval")
  expect_equal(object[, cols], expected[, cols])
  expect_equal(object$steiger_pval / expected$steiger_pval, 1)
}

test_that("directionality", {
  o <- directionality_test(dat)
  expect_true(nrow(o) == 1)
})

test_that("directionality cc", {
  dat$r.outcome <- get_r_from_lor(
    dat$beta.outcome,
    dat$eaf.outcome,
    dat$samplesize.outcome / 2,
    dat$samplesize.outcome / 2,
    0.1
  )
  o <- directionality_test(dat)
  expect_true(nrow(o) == 1)
})

test_that("steiger filtering", {
  dat <- expect_warning(steiger_filtering(dat))
  expect_true("steiger_pval" %in% names(dat))
})

test_that("directionality_test() sums r2 over the same variants for both traits (#710)", {
  d <- data.frame(
    SNP = c("rs1", "rs2", "rs3", "rs4"),
    id.exposure = "exp",
    exposure = "exp",
    id.outcome = "out",
    outcome = "out",
    pval.exposure = c(1e-12, 1e-6, 2e-10, 5e-8),
    pval.outcome = c(0.03, 1e-4, 0.2, 0.01),
    samplesize.exposure = 30000,
    samplesize.outcome = 50000
  )
  expected <- directionality_test(d[-2, ])

  # An exposure p-value of 0 gives no r for rs2, so rs2 is left out of both sums
  d_exp0 <- d
  d_exp0$pval.exposure[2] <- 0
  a <- suppressWarnings(directionality_test(d_exp0))
  expect_same_steiger(a, expected)

  # Likewise for an outcome p-value of 0, which used to stop with an error
  d_out0 <- d
  d_out0$pval.outcome[2] <- 0
  b <- suppressWarnings(directionality_test(d_out0))
  expect_same_steiger(b, expected)
})

test_that("directionality_test() leaves out a variant with no p-value instead of recycling r values", {
  d <- data.frame(
    SNP = c("rs1", "rs2", "rs3", "rs4"),
    id.exposure = "exp",
    exposure = "exp",
    id.outcome = "out",
    outcome = "out",
    pval.exposure = c(1e-12, 1e-6, 2e-10, 5e-8),
    pval.outcome = c(0.03, 1e-4, 0.2, 0.01),
    samplesize.exposure = 30000,
    samplesize.outcome = 50000
  )
  expected <- directionality_test(d[-2, ])

  d_exp_na <- d
  d_exp_na$pval.exposure[2] <- NA
  expect_no_warning(a <- directionality_test(d_exp_na))
  expect_same_steiger(a, expected)

  d_out_na <- d
  d_out_na$pval.outcome[2] <- NA
  expect_no_warning(b <- directionality_test(d_out_na))
  expect_same_steiger(b, expected)
})

test_that("directionality_test() uses the sample sizes of the variants in the r2 sums", {
  d <- data.frame(
    SNP = c("rs1", "rs2", "rs3", "rs4"),
    id.exposure = "exp",
    exposure = "exp",
    id.outcome = "out",
    outcome = "out",
    pval.exposure = c(1e-12, 1e-6, 2e-10, 5e-8),
    pval.outcome = c(0.03, 1e-4, 0.2, 0.01),
    samplesize.exposure = c(30000, 10000, 32000, 28000),
    samplesize.outcome = c(50000, 20000, 52000, 48000)
  )
  expected <- directionality_test(d[-2, ])

  # A missing sample size used to make steiger_pval NA
  d_exp_na <- d
  d_exp_na$samplesize.exposure[2] <- NA
  expect_same_steiger(directionality_test(d_exp_na), expected)

  d_out_na <- d
  d_out_na$samplesize.outcome[2] <- NA
  expect_same_steiger(directionality_test(d_out_na), expected)

  # A variant dropped for a p-value of 0 no longer counts in the mean sample size
  d_exp0 <- d
  d_exp0$pval.exposure[2] <- 0
  expect_same_steiger(suppressWarnings(directionality_test(d_exp0)), expected)
})

test_that("mr_steiger() accepts a single sample size for all variants", {
  p_exp <- c(1e-12, 1e-6, 2e-10, 5e-8)
  p_out <- c(0.03, 1e-4, 0.2, 0.01)
  r <- rep(NA_real_, 4)
  one <- suppressMessages(mr_steiger(p_exp, p_out, 30000, 50000, r, r))
  each <- suppressMessages(mr_steiger(p_exp, p_out, rep(30000, 4), rep(50000, 4), r, r))
  expect_equal(one$r2_exp, each$r2_exp)
  expect_equal(one$r2_out, each$r2_out)
  expect_equal(one$steiger_test / each$steiger_test, 1)
})
