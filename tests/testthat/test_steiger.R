context("steiger")

# dat <- make_dat("ieu-a-2", "ieu-a-7")
load(system.file("extdata", "test_commondata.RData", package = "TwoSampleMR"))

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
  cols <- c("snp_r2.exposure", "snp_r2.outcome", "correct_causal_direction", "steiger_pval")
  expected <- directionality_test(d[-2, ])[, cols]

  # An exposure p-value of 0 gives no r for rs2, so rs2 is left out of both sums
  d_exp0 <- d
  d_exp0$pval.exposure[2] <- 0
  a <- suppressWarnings(directionality_test(d_exp0))
  expect_equal(a[, cols], expected)

  # Likewise for an outcome p-value of 0, which used to stop with an error
  d_out0 <- d
  d_out0$pval.outcome[2] <- 0
  b <- suppressWarnings(directionality_test(d_out0))
  expect_equal(b[, cols], expected)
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
  cols <- c("snp_r2.exposure", "snp_r2.outcome", "correct_causal_direction", "steiger_pval")
  expected <- directionality_test(d[-2, ])[, cols]

  d_exp_na <- d
  d_exp_na$pval.exposure[2] <- NA
  expect_no_warning(a <- directionality_test(d_exp_na))
  expect_equal(a[, cols], expected)

  d_out_na <- d
  d_out_na$pval.outcome[2] <- NA
  expect_no_warning(b <- directionality_test(d_out_na))
  expect_equal(b[, cols], expected)
})
