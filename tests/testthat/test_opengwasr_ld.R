# clump_data() and ld_matrix() call opengwasr (og_clump(), og_ld_matrix()), mocked here at that
# boundary; the PLINK tests run PLINK on a small synthetic reference, and skip without a binary.

bmi_dat <- function(state) {
  suppressWarnings(extract_instruments("ukb-b-19953"))
}

test_that("clump_data() clumps through og_clump(), in the LD Store matched from the Analyses, at the LD Store's own thresholds", {
  state <- local_fake_opengwasr()
  ld <- local_fake_ld()
  dat <- bmi_dat()
  out <- clump_data(dat)

  asked <- ld$calls[[1]]
  expect_equal(asked$fn, "og_clump")
  expect_null(ld_used(asked$src))
  expect_null(asked$r2)
  expect_null(asked$kb)
  expect_equal(asked$data$cpra, cpra_of(dat$SNP))
  expect_equal(unique(asked$data$id), bmi_id)
  expect_equal(asked$data$z, abs(qnorm(dat$pval.exposure / 2)))

  expect_equal(out$SNP, dat$SNP[seq(1, nrow(dat), by = 2)])
  expect_equal(names(out)[seq_along(names(dat))], names(dat))
  expect_equal(unique(out$clump_ld.exposure), "hgdp1kgp-v2-EUR-k10")
  expect_equal(unique(out$clump_ld_choice.exposure), "matched")
  expect_equal(unique(out$clump_r2.exposure), 0.0319)
  expect_equal(unique(out$clump_kb.exposure), 10000)
})

test_that("clump_data() sends clump_r2 and clump_kb only when they are set", {
  local_fake_opengwasr()
  ld <- local_fake_ld()
  dat <- bmi_dat()
  clump_data(dat, clump_r2 = 0.1, clump_kb = 500)
  expect_equal(ld$calls[[1]]$r2, 0.1)
  expect_equal(ld$calls[[1]]$kb, 500)
})

test_that("clump_data() leaves out variants above clump_p1", {
  local_fake_opengwasr()
  ld <- local_fake_ld()
  dat <- bmi_dat()
  cut <- sort(dat$pval.exposure)[5]
  clump_data(dat, clump_p1 = cut)
  expect_equal(nrow(ld$calls[[1]]$data), 5)
})

test_that("pop is an ancestry for the LD Store, and 'legacy' says it is gone", {
  local_fake_opengwasr()
  ld <- local_fake_ld()
  dat <- bmi_dat()
  clump_data(dat, pop = "EAS")
  expect_equal(ld_used(ld$calls[[1]]$src), "EAS")
  expect_message(clump_data(dat, pop = "legacy"), class = "twosamplemr_deprecated_argument")
  expect_equal(ld_used(ld$calls[[2]]$src), "EUR")
})

test_that("data whose ids name no Analysis are refused, asking for pop or bfile; pop may be an LD Store id", {
  local_fake_opengwasr()
  ld <- local_fake_ld()
  dat <- bmi_dat()
  dat$id.exposure <- "from-a-file"
  expect_error(clump_data(dat), class = "twosamplemr_ld_needs_pop")
  expect_error(clump_data(dat), "pop")
  expect_length(ld$calls, 0)
  clump_data(dat, pop = "EUR")
  expect_equal(ld_used(ld$calls[[1]]$src), "EUR")
  clump_data(dat, pop = "hgdp1kgp-v2-AFR-k10")
  expect_equal(ld_used(ld$calls[[2]]$src), "hgdp1kgp-v2-AFR-k10")
})

test_that("the API Source's own LD Store is used by ld_matrix() without pop; plain og_api() uses EUR; pop wins", {
  afr <- api_source(ld = "AFR")
  plain <- api_source()
  ld <- local_fake_ld()
  alids <- c("16:53767042:T:C", "2:24913997:T:A")

  ld_matrix(alids, src = afr)
  expect_identical(ld$calls[[1]]$src, afr)

  ld_matrix(alids, src = plain)
  expect_equal(ld_used(ld$calls[[2]]$src), "EUR")

  ld_matrix(alids, pop = "SAS", src = afr)
  expect_equal(ld_used(ld$calls[[3]]$src), "SAS")
})

test_that("pop and the European default are the user's Source with that LD Store: its URL and key are kept", {
  withr::local_envvar(OPENGWAS_URL = "https://elsewhere.invalid", OPENGWAS_DEV_KEY = "other-key")
  mine <- api_source()
  ld <- local_fake_ld()
  alids <- c("16:53767042:T:C", "2:24913997:T:A")
  ld_matrix(alids, src = mine)
  ld_matrix(alids, pop = "SAS", src = mine)
  for (call in ld$calls) {
    expect_s3_class(call$src, "og_api_source")
    expect_equal(call$src$url, mine$url)
    expect_equal(call$src$credentials()$key, "test-key")
  }
  expect_equal(vapply(ld$calls, function(x) ld_used(x$src), ""), c("EUR", "SAS"))
})

test_that("dat_to_MRInput()'s LD matrix comes from the API Source's own LD Store without pop", {
  afr <- api_source(ld = "AFR")
  local_fake_opengwasr()
  dat <- bmi_dat()[1:3, ]
  used <- character()
  testthat::local_mocked_bindings(
    og_ld_matrix = function(src, variants, fill = NULL) {
      used <<- c(used, ld_used(src))
      v <- cpra_of(dat$SNP)
      m <- diag(3)
      dimnames(m) <- list(v, v)
      structure(m, class = c("og_ld_matrix", "matrix", "array"))
    },
    .package = "opengwasr"
  )
  suppressMessages(ld_for_mr_input(dat, pop = NULL, bfile = NULL, plink_bin = NULL, src = afr))
  suppressMessages(ld_for_mr_input(dat, pop = "EAS", bfile = NULL, plink_bin = NULL, src = afr))
  expect_equal(used, c("AFR", "EAS"))
})

test_that("clump_data() on own data uses the API Source's own LD Store without pop, and refuses as before without one", {
  afr <- api_source(ld = "AFR")
  plain <- api_source()
  local_fake_opengwasr()
  ld <- local_fake_ld()
  dat <- bmi_dat()
  dat$id.exposure <- "from-a-file"

  clump_data(dat, src = afr)
  expect_identical(ld$calls[[1]]$src, afr)

  expect_error(clump_data(dat, src = plain), class = "twosamplemr_ld_needs_pop")
  expect_length(ld$calls, 1)

  clump_data(dat, pop = "EUR", src = afr)
  expect_equal(ld_used(ld$calls[[2]]$src), "EUR")
})

test_that("read_exposure_data(clump = TRUE) on a file refuses without pop", {
  local_fake_opengwasr()
  local_fake_ld()
  f <- system.file("extdata", "bmi.txt", package = "TwoSampleMR")
  expect_error(
    suppressMessages(read_exposure_data(f, clump = TRUE)),
    class = "twosamplemr_ld_needs_pop"
  )
})

test_that("complete_ld() sets unmeasured pairs to 0 with a message, except with a PLINK Reference", {
  m <- matrix(c(1, 0.2, NA, 0.2, 1, NA, NA, NA, 1), 3)
  dimnames(m) <- list(letters[1:3], letters[1:3])
  expect_message(out <- complete_ld(m, plink = FALSE), "2 pair.*set to 0")
  expect_equal(sum(is.na(out)), 0)
  expect_equal(out["a", "c"], 0)
  expect_equal(out["a", "b"], 0.2)
  expect_silent(complete_ld(diag(2), plink = FALSE))
  expect_silent(same <- complete_ld(m, plink = TRUE))
  expect_equal(same, m)
})

test_that("variants with no CPRA are left out, with a message saying so", {
  local_fake_opengwasr()
  ld <- local_fake_ld()
  dat <- bmi_dat()
  dat$pos.exposure[2] <- NA
  dat$SNP[2] <- "not-an-rsid"
  expect_message(out <- clump_data(dat), "could not be given a CPRA")
  expect_equal(nrow(ld$calls[[1]]$data), nrow(dat) - 1)
  expect_false("not-an-rsid" %in% out$SNP)
})

test_that("an rsID without a position is looked up, for the CPRA opengwasr names", {
  local_fake_opengwasr()
  ld <- local_fake_ld()
  dat <- bmi_dat()
  looked_up <- fixture("tophits-bmi")[, c("cpra", "rsid", "ref", "alt")]
  dat$chr.exposure <- NULL
  dat$pos.exposure <- NULL
  testthat::local_mocked_bindings(
    og_variants_rsid = function(src, rsids, releases = NULL) looked_up[looked_up$rsid %in% rsids, ],
    .package = "opengwasr"
  )
  clump_data(dat)
  expect_equal(ld$calls[[1]]$data$cpra, cpra_of(dat$SNP))
})

test_that("a CPRA as SNP is used as it is", {
  local_fake_opengwasr()
  ld <- local_fake_ld()
  dat <- bmi_dat()
  dat$chr.exposure <- NULL
  dat$pos.exposure <- NULL
  dat$SNP <- cpra_of(dat$SNP)
  clump_data(dat)
  expect_equal(ld$calls[[1]]$data$cpra, dat$SNP)
})

test_that("with bfile the LD Source is og_local(bfile =, plink =), and PLINK's thresholds are TwoSampleMR's old ones", {
  local_fake_opengwasr()
  ld <- local_fake_ld()
  made <- NULL
  testthat::local_mocked_bindings(
    og_local = function(gwas = NULL, plink = NULL, bfile = NULL, ...) {
      made <<- list(gwas = gwas, bfile = bfile, plink = plink)
      structure(list(ld = structure(list(path = bfile), class = "og_plink_reference")), class = "fake_source")
    },
    .package = "opengwasr"
  )
  dat <- bmi_dat()
  clump_data(dat, bfile = "/ref/EUR", plink_bin = "/bin/plink")
  # An LD-only Local Source: no Store Releases, and nothing of the API Source.
  expect_equal(made, list(gwas = NULL, bfile = "/ref/EUR", plink = "/bin/plink"))
  expect_s3_class(ld_used(ld$calls[[1]]$src), "og_plink_reference")
  expect_equal(ld$calls[[1]]$r2, 0.001)
  expect_equal(ld$calls[[1]]$kb, 10000)
  expect_equal(ld$calls[[1]]$data$rsid, dat$rsid.exposure)
  clump_data(dat, bfile = "/ref/EUR", clump_r2 = 0.01, clump_kb = 1000)
  expect_equal(ld$calls[[2]]$r2, 0.01)
  expect_equal(ld$calls[[2]]$kb, 1000)
})

test_that("a refusal from opengwasr reaches the user", {
  local_fake_opengwasr()
  testthat::local_mocked_bindings(
    og_clump = function(...) {
      stop(structure(
        class = c("opengwasr_ld_refusal", "error", "condition"),
        list(message = "refused", call = NULL)
      ))
    },
    .package = "opengwasr"
  )
  expect_error(
    clump_data(bmi_dat(), clump_r2 = 0.001, clump_kb = 10000),
    class = "opengwasr_ld_refusal"
  )
})

test_that("ld_matrix() reads an LD Store, in the European one by default, and names the matrix by CPRA", {
  local_fake_opengwasr()
  ld <- local_fake_ld()
  alids <- c("16:53767042:T:C", "2:24913997:T:A")
  m <- ld_matrix(alids)
  expect_equal(ld_used(ld$calls[[1]]$src), "EUR")
  expect_equal(ld$calls[[1]]$variants, alids)
  expect_null(ld$calls[[1]]$fill)
  expect_equal(rownames(m), alids)
  expect_equal(colnames(m), alids)
  expect_false(inherits(m, "og_ld_matrix"))
  expect_true(is.matrix(m))
  ld_matrix(alids, pop = "SAS", fill = 0)
  expect_equal(ld_used(ld$calls[[2]]$src), "SAS")
  expect_equal(ld$calls[[2]]$fill, 0)
  # The old argument is retired: TRUE is `fill = 0`, which opengwasr says it replaces it with.
  expect_message(ld_matrix(alids, fill_below_t_far = TRUE), class = "twosamplemr_deprecated_argument")
  expect_equal(ld$calls[[3]]$fill, 0)
})

test_that("ld_matrix() says with_alleles and 'legacy' no longer apply", {
  local_fake_opengwasr()
  ld <- local_fake_ld()
  expect_message(
    ld_matrix("16:53767042:T:C", with_alleles = FALSE),
    class = "twosamplemr_deprecated_argument"
  )
  expect_message(
    ld_matrix("16:53767042:T:C", pop = "legacy"),
    class = "twosamplemr_deprecated_argument"
  )
  expect_equal(ld_used(ld$calls[[2]]$src), "EUR")
})

test_that("harmonise_ld_dat() works on a matrix named by CPRA, which it names as a PLINK matrix is", {
  local_fake_opengwasr()
  dat <- bmi_dat()[1:4, ]
  dat$beta.outcome <- 0.1
  alid <- cpra_of(dat$SNP)
  m <- diag(4)
  dimnames(m) <- list(alid, alid)
  out <- harmonise_ld_dat(dat, m)
  expect_equal(nrow(out$x), 4)
  expect_equal(rownames(out$ld), dat$SNP)
  expect_equal(colnames(out$ld), dat$SNP)
})

test_that("ldsc_h2() and ldsc_rg() stop with a placeholder error naming their opengwasr ticket", {
  expect_error(ldsc_h2("ukb-b-19953"), class = "twosamplemr_not_yet_available")
  expect_error(
    ldsc_rg("ukb-b-19953", "ebi-a-GCST003116"),
    "opengwas/opengwasr#26",
    class = "twosamplemr_not_yet_available"
  )
})

# --- PLINK, on the synthetic reference --------------------------------------------------------------

plink_ref_path <- function() file.path(normalizePath(test_path("fixtures", "plink")), "ref")

skip_without_plink <- function() {
  skip_if_not_installed("opengwasr")
  ok <- tryCatch(
    {
      opengwasr::og_local(bfile = plink_ref_path())
      TRUE
    },
    opengwasr_plink_not_found = function(e) FALSE
  )
  if (!ok) skip("No PLINK binary found (genetics.binaRies, or plink on the PATH).")
}

plink_dat <- function() {
  bim <- utils::read.table(
    paste0(plink_ref_path(), ".bim"),
    col.names = c("chr", "rsid", "cm", "bp", "a1", "a2"),
    stringsAsFactors = FALSE
  )
  chr16 <- bim[bim$chr == 16 & bim$bp < 54000000, ]
  data.frame(
    SNP = chr16$rsid,
    chr.exposure = as.character(chr16$chr),
    pos.exposure = chr16$bp,
    effect_allele.exposure = chr16$a1,
    other_allele.exposure = chr16$a2,
    pval.exposure = c(1e-30, 1e-20, 1e-10)[seq_len(nrow(chr16))],
    id.exposure = "mine",
    stringsAsFactors = FALSE
  )
}

test_that("PLINK: clump_data(bfile =) keeps the strongest variant of variants in LD", {
  skip_without_plink()
  local_no_credentials()
  dat <- plink_dat()
  expect_equal(nrow(dat), 3)
  out <- expect_plink_warning(suppressMessages(clump_data(dat, bfile = plink_ref_path())), plink_ref_path())
  expect_equal(out$SNP, "rs1421085")
  expect_equal(out$clump_ld_choice.exposure, "user")
  expect_equal(out$clump_r2.exposure, 0.001)
  expect_equal(out$clump_kb.exposure, 10000)
})

test_that("PLINK: ld_matrix(bfile =) is named <rsid>_<a1>_<a2>", {
  skip_without_plink()
  local_no_credentials()
  m <- expect_plink_warning(
    suppressMessages(ld_matrix(c("rs1421085", "rs1558902"), bfile = plink_ref_path())),
    plink_ref_path()
  )
  expect_equal(nrow(m), 2)
  expect_true(all(grepl("^rs[0-9]+_[ACGT]_[ACGT]$", rownames(m))))
  expect_equal(unname(diag(m)), c(1, 1))
  expect_false(is.na(m[1, 2]))
})

test_that("PLINK: every variant of the reference is clumped and matched by rsID, with no API", {
  skip_without_plink()
  local_no_credentials()
  bim <- utils::read.table(paste0(plink_ref_path(), ".bim"), stringsAsFactors = FALSE)
  dat <- data.frame(
    SNP = bim$V2,
    pval.exposure = seq(1e-30, 1e-10, length.out = nrow(bim)),
    id.exposure = "mine",
    stringsAsFactors = FALSE
  )
  dat$SNP[1] <- "rs0000000" # not in the reference
  expect_plink_warning(
    expect_message(out <- clump_data(dat, bfile = plink_ref_path()), "1"),
    plink_ref_path()
  )
  expect_false("rs0000000" %in% out$SNP)
  expect_true(nrow(out) > 1)
  expect_true(all(out$SNP %in% bim$V2))
})

test_that("PLINK: clump_data() clumps each id.exposure on its own, as clumping each alone did", {
  skip_without_plink()
  local_no_credentials()
  a <- plink_dat()
  a$id.exposure <- "a"
  b <- plink_dat()
  b$id.exposure <- "b"
  b$pval.exposure <- rev(b$pval.exposure)
  both <- rbind(a, b)
  out <- expect_plink_warning(suppressMessages(clump_data(both, bfile = plink_ref_path())), plink_ref_path())
  # TwoSampleMR's old split: each id clumped in a call of its own.
  alone <- rbind(
    suppressMessages(clump_data(a, bfile = plink_ref_path())),
    suppressMessages(clump_data(b, bfile = plink_ref_path()))
  )
  rownames(alone) <- NULL
  expect_equal(out, alone)
  # Each id keeps its own strongest variant (as one set, `b`'s would lose to `a`'s, in LD with it).
  expect_equal(out$id.exposure, c("a", "b"))
  expect_equal(out$SNP, c("rs1421085", "rs9939609"))
})

test_that("clump_data() clumps each id on its own, as before, each in its own LD Store", {
  local_fake_opengwasr()
  ld <- local_fake_ld(keep = "all")
  dat <- bmi_dat()
  other <- dat[1:5, ]
  other$id.exposure <- cad_id
  both <- rbind(dat, other)
  out <- clump_data(both)
  # One call: og_clump(by_analysis = TRUE) clumps each Analysis, named by `id.exposure`, on its own,
  # and matches each to its own LD Store.
  expect_length(ld$calls, 1)
  expect_true(ld$calls[[1]]$by_analysis)
  expect_equal(ld$calls[[1]]$data$id, both$id.exposure)
  expect_equal(nrow(out), nrow(both))
  expect_equal(out$SNP, both$SNP)
  expect_equal(out$id.exposure, both$id.exposure)
})

test_that("a mix of Analyses and own data says which ids have no Analysis", {
  local_fake_opengwasr()
  local_fake_ld()
  dat <- bmi_dat()
  dat$id.exposure[1:2] <- "mine"
  expect_error(clump_data(dat), "mine", class = "twosamplemr_ld_needs_pop")
})

plink_mr_dat <- function() {
  x <- plink_dat()
  x$beta.exposure <- 0.1
  x$se.exposure <- 0.01
  x$beta.outcome <- 0.1
  x$se.outcome <- 0.01
  x$exposure <- "e"
  x$outcome <- "o"
  x$id.outcome <- "o"
  x$mr_keep <- TRUE
  x
}

test_that("pop on a Local Source is refused by TwoSampleMR, naming the API Source and a PLINK Reference", {
  skip_without_plink()
  local_no_credentials()
  src <- opengwasr::og_local(bfile = plink_ref_path())
  dat <- plink_dat()
  e <- tryCatch(clump_data(dat, pop = "EUR", src = src), error = identity)
  expect_s3_class(e, "twosamplemr_pop_local")
  expect_equal(e$pop, "EUR")
  expect_equal(e$src_kind, "local")
  expect_match(conditionMessage(e), "clump_data(dat, pop = \"EUR\", src = opengwasr::og_api())", fixed = TRUE)
  expect_match(conditionMessage(e), "og_local(gwas = , bfile = )", fixed = TRUE)
  expect_error(ld_matrix(dat$SNP, pop = "SAS", src = src), class = "twosamplemr_pop_local")
  expect_error(
    ld_for_mr_input(plink_mr_dat(), pop = "EUR", bfile = NULL, plink_bin = NULL, src = src),
    class = "twosamplemr_pop_local"
  )
})

test_that("bfile's 0.001/10000 defaults are TwoSampleMR's; a Source's own PLINK Reference gets none", {
  skip_without_plink()
  local_no_credentials()
  dat <- plink_dat()
  src <- opengwasr::og_local(bfile = plink_ref_path())
  expect_error(clump_data(dat, src = src), class = "opengwasr_plink_settings_required")
  out <- expect_plink_warning(suppressMessages(clump_data(dat, bfile = plink_ref_path())), plink_ref_path())
  expect_equal(out$clump_r2.exposure, 0.001)
  expect_equal(out$clump_kb.exposure, 10000)
})

test_that("PLINK LD with bfile needs no credentials: the default Source is never made", {
  skip_without_plink()
  local_no_credentials()
  x <- plink_mr_dat()
  # As users call them: `src` defaults to TwoSampleMR's Source, which needs credentials.
  matrix_with_default_source <- function(src = twosamplemr_source()) {
    ld_matrix(x$SNP, bfile = plink_ref_path(), src = src)
  }
  mr_input_with_default_source <- function(src = twosamplemr_source()) {
    ld_for_mr_input(x, pop = NULL, bfile = plink_ref_path(), plink_bin = NULL, src = src)
  }
  m <- expect_plink_warning(suppressMessages(matrix_with_default_source()), plink_ref_path())
  expect_equal(sub("_.*", "", rownames(m)), x$SNP)
  out <- suppressMessages(mr_input_with_default_source())
  expect_false(anyNA(out$ld))
  expect_equal(rownames(out$ld), x$SNP)
})

test_that("dat_to_MRInput(get_correlations = TRUE, bfile =) needs no credentials", {
  skip_without_plink()
  skip_if_not_installed("MendelianRandomization")
  local_no_credentials()
  out <- expect_plink_warning(
    suppressMessages(dat_to_MRInput(
      plink_mr_dat(),
      get_correlations = TRUE,
      bfile = plink_ref_path()
    )),
    plink_ref_path()
  )
  expect_length(out, 1)
})

test_that("the LD Store path through dat_to_MRInput() leaves the pairs opengwasr lacks NA and zeros them itself, with a message", {
  local_fake_opengwasr()
  dat <- bmi_dat()[1:3, ]
  seen <- NULL
  testthat::local_mocked_bindings(
    og_ld_matrix = function(src, variants, fill = NULL) {
      seen <<- list(fill = fill)
      v <- cpra_of(dat$SNP)
      m <- diag(3)
      m[1, 2] <- m[2, 1] <- NA
      dimnames(m) <- list(v, v)
      structure(m, class = c("og_ld_matrix", "matrix", "array"))
    },
    .package = "opengwasr"
  )
  expect_message(
    out <- ld_for_mr_input(dat, pop = "EUR", bfile = NULL, plink_bin = NULL, src = NULL),
    "set to 0"
  )
  expect_null(seen$fill)
  expect_false(anyNA(out$ld))
})

test_that("TwoSampleMR's Sources name it as the caller", {
  seen <- NULL
  testthat::local_mocked_bindings(
    og_api = function(..., caller = NULL) {
      seen <<- caller
      structure(list(), class = "fake_source")
    },
    .package = "opengwasr"
  )
  twosamplemr_source()
  expect_match(seen, "^TwoSampleMR/0\\.8\\.0$")
})
