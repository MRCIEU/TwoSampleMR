context("harmonise")

set.seed(1)

# disable strings as factors, but re-enable upon exit
old <- options(stringsAsFactors = FALSE)
on.exit(options(old), add = TRUE)

df <- data.frame(
  "SNP" = c("9_69001927_C_T", "9_69459263_A_G", "9_69508544_G_A"),
  "effect_allele" = c("T", "G", "A"),
  "other_allele" = c("C", "A", "G"),
  "se" = c(0.01664, 0.02038, 0.04585),
  "beta" = c(0.367464, -0.265656, 0.254032),
  "eaf" = c(0.319894, 0.39234, 0.343751),
  "pval" = c(0.250677, 0.498338, 0.459907),
  "n" = c(30100, 30100, 30100),
  "pheno_id" = c("traita", "traita", "traita")
)

df_exp <- format_data(
  df,
  type = "exposure",
  snp_col = "SNP",
  pval_col = "pval",
  beta_col = "beta",
  se_col = "se",
  effect_allele_col = "effect_allele",
  other_allele_col = "other_allele",
  eaf_col = "eaf",
  phenotype_col = "pheno_id",
  samplesize_col = "n"
)

df_out <- format_data(
  df,
  type = "outcome",
  snp_col = "SNP",
  pval_col = "pval",
  beta_col = "beta",
  se_col = "se",
  effect_allele_col = "effect_allele",
  other_allele_col = "other_allele",
  eaf_col = "eaf",
  phenotype_col = "pheno_id",
  samplesize_col = "n"
)

test_that("harmonise_data works when exposure and outcome df are 1 row.", {
  for (i in seq(1, 3)) {
    result <- harmonise_data(
      exposure_dat = df_exp[1, ],
      outcome_dat = df_out[1, ],
      action = 1
    )
    expect_equal(nrow(result), 1)
  }
})

test_that("harmonise_data works when there are no matching SNPs.", {
  for (i in seq(1, 3)) {
    df_out$SNP <- paste(df_out$SNP, "foo", sep = "_")
    result <- harmonise_data(
      exposure_dat = df_exp,
      outcome_dat = df_out,
      action = 1
    )
    expect_equal(nrow(result), 0)
  }
})

test_that("harmonise_data explains when outcome extraction returned no data", {
  expect_error(harmonise_data(df_exp, NULL), "No outcome data.*requested SNPs")
  expect_error(harmonise_data(df_exp, data.frame()), "No outcome data.*requested SNPs")
  expect_equal(nrow(harmonise_data(df_exp, df_out[0, ])), 0)
})

# rs1 matches, rs2 has incompatible alleles, rs3 is palindromic with allele frequencies near
# one half, rs4 is palindromic (C/G) with clear allele frequencies
reserved_exp <- data.frame(
  SNP = c("rs1", "rs2", "rs3", "rs4"),
  id.exposure = "e",
  exposure = "e",
  effect_allele.exposure = c("A", "A", "A", "C"),
  other_allele.exposure = c("G", "G", "T", "G"),
  beta.exposure = 0.1,
  se.exposure = 0.01,
  eaf.exposure = c(0.2, 0.2, 0.48, 0.2),
  pval.exposure = 1e-10
)
reserved_out <- data.frame(
  SNP = c("rs1", "rs2", "rs3", "rs4"),
  id.outcome = "o",
  outcome = "o",
  effect_allele.outcome = c("A", "A", "A", "C"),
  other_allele.outcome = c("G", "C", "T", "G"),
  beta.outcome = 0.02,
  se.outcome = 0.01,
  eaf.outcome = c(0.2, 0.2, 0.48, 0.2),
  pval.outcome = 0.05
)
keep_by_snp <- function(dat) dat$mr_keep[order(dat$SNP)]

test_that("harmonise_data() is not affected by input columns named like its internal columns", {
  for (action in 1:3) {
    expected <- keep_by_snp(suppressMessages(harmonise_data(reserved_exp, reserved_out, action)))
    for (col in c("remove", "palindromic", "ambiguous", "action")) {
      e <- reserved_exp
      e[[col]] <- "user value"
      expect_warning(
        res <- suppressMessages(harmonise_data(e, reserved_out, action)),
        "uses internally"
      )
      expect_equal(keep_by_snp(res), expected)
      expect_equal(res[[paste0(col, ".exposure")]], rep("user value", 4))

      o <- reserved_out
      o[[col]] <- "user value"
      expect_warning(
        res <- suppressMessages(harmonise_data(reserved_exp, o, action)),
        "uses internally"
      )
      expect_equal(keep_by_snp(res), expected)
      expect_equal(res[[paste0(col, ".outcome")]], rep("user value", 4))
    }
  }
  expect_equal(
    keep_by_snp(suppressMessages(harmonise_data(reserved_exp, reserved_out, 2))),
    c(TRUE, FALSE, FALSE, TRUE)
  )
})

test_that("harmonise_data() stops if a reserved column cannot be renamed", {
  e <- reserved_exp
  e$remove <- 1
  e$remove.exposure <- 2
  expect_error(suppressMessages(harmonise_data(e, reserved_out)), "remove.exposure")
})

test_that("harmonise_data() reads allele columns of logical values as T and F", {
  # A column of T alleles becomes logical when read with read.csv()
  e <- data.frame(
    SNP = c("rs1", "rs2", "rs3"),
    id.exposure = "e",
    exposure = "e",
    effect_allele.exposure = TRUE,
    other_allele.exposure = c("C", "G", "C"),
    beta.exposure = 0.1,
    se.exposure = 0.01,
    eaf.exposure = 0.2,
    pval.exposure = 1e-10
  )
  o <- data.frame(
    SNP = c("rs1", "rs2", "rs3"),
    id.outcome = "o",
    outcome = "o",
    effect_allele.outcome = c("T", "G", "A"),
    other_allele.outcome = c("C", "T", "G"),
    beta.outcome = c(0.01, 0.02, 0.03),
    se.outcome = 0.01,
    eaf.outcome = c(0.2, 0.8, 0.2),
    pval.outcome = 0.05
  )
  res <- suppressMessages(harmonise_data(e, o))
  res <- res[order(res$SNP), ]
  expect_equal(res$effect_allele.exposure, c("T", "T", "T"))
  expect_equal(res$mr_keep, c(TRUE, TRUE, TRUE))
  expect_equal(res$beta.outcome, c(0.01, -0.02, 0.03))

  # The same as with the alleles given as text
  e_text <- e
  e_text$effect_allele.exposure <- "T"
  res_text <- suppressMessages(harmonise_data(e_text, o))
  res_text <- res_text[order(res_text$SNP), ]
  expect_equal(res$mr_keep, res_text$mr_keep)
  expect_equal(res$beta.outcome, res_text$beta.outcome)
})
