skip_if_opengwas_tests_disabled <- function() {
  if (!identical(Sys.getenv("TWOSAMPLEMR_ENABLE_OPENGWAS_TESTS"), "TRUE")) {
    skip("Tests requiring OpenGWAS.")
  } else {
    invisible()
  }
}

# opengwasr answers TwoSampleMR's data calls. Its fake Data API is internal to opengwasr's own tests,
# so these tests replace opengwasr's functions at the boundary TwoSampleMR calls, with small data
# frames recorded from real opengwasr output (see fixtures/record-fixtures.R).
fixture <- function(name) readRDS(test_path("fixtures", paste0(name, ".rds")))

bmi_id <- "OGS-00009:ukb-b-19953"
cad_id <- "OGS-00011:GCST003116"

# The calls opengwasr received, most recent last, are in `$calls`.
local_fake_opengwasr <- function(empty = character(), env = parent.frame()) {
  analyses <- fixture("analyses")
  tophits <- list(
    "OGS-00009:ukb-b-19953" = fixture("tophits-bmi"),
    "OGS-00011:GCST003116" = fixture("tophits-cad")
  )
  canonical <- c(
    "ukb-b-19953" = bmi_id,
    "ebi-a-GCST003116" = cad_id,
    stats::setNames(c(bmi_id, cad_id), c(bmi_id, cad_id))
  )
  associations <- fixture("associations-cad")
  state <- new.env()
  state$calls <- list()
  note <- function(fn, args) state$calls[[length(state$calls) + 1]] <- list(fn = fn, args = args)

  testthat::local_mocked_bindings(
    og_api = fake_og_api,
    og_ld_resource = fake_og_ld_resource,
    og_tophits = function(
      src,
      analyses,
      threshold = 5e-8,
      limit = 1000,
      observed_only = FALSE,
      clump = TRUE,
      r2 = NULL,
      kb = NULL,
      original_units = FALSE,
      releases = NULL
    ) {
      note(
        "og_tophits",
        list(
          src = src,
          analyses = analyses,
          threshold = threshold,
          limit = limit,
          clump = clump,
          r2 = r2,
          kb = kb
        )
      )
      rows <- lapply(analyses, function(a) {
        id <- canonical[[a]]
        if (id %in% empty) {
          return(NULL)
        }
        out <- tophits[[id]]
        if (!clump) {
          out <- out[, !grepl("^clump_", names(out))]
        }
        out
      })
      out <- do.call(rbind, rows)
      if (is.null(out)) tophits[[bmi_id]][0, ] else out
    },
    og_associations = function(
      src,
      variants,
      analyses,
      observed_only = FALSE,
      original_units = FALSE,
      releases = NULL
    ) {
      note("og_associations", list(src = src, variants = variants, analyses = analyses))
      # BMI's Associations of its own instruments are its recorded top hits.
      clump_cols <- c("clump_ld", "clump_ld_choice", "clump_r2", "clump_kb", "clump_size")
      bmi <- tophits[[bmi_id]][, setdiff(names(tophits[[bmi_id]]), clump_cols)]
      served <- list(bmi, associations)
      names(served) <- c(bmi_id, cad_id)
      rows <- lapply(analyses, function(a) {
        x <- served[[canonical[[a]]]]
        x[x$rsid %in% variants | x$cpra %in% variants, ]
      })
      do.call(rbind, rows)
    },
    og_analyses = function(src, ids = NULL, releases = NULL) {
      note("og_analyses", list(src = src, ids = ids))
      if (is.null(ids)) {
        return(analyses)
      }
      row <- match(ids, analyses$requested_id)
      row[is.na(row)] <- match(ids, analyses$id)[is.na(row)]
      unknown <- ids[is.na(row)]
      found <- analyses[row[!is.na(row)], ]
      found$requested_id <- ids[!is.na(row)]
      if (length(unknown) > 0) {
        stop(structure(
          class = c("opengwasr_analysis_not_found", "error", "condition"),
          list(message = "Identifiers that name no Analysis", call = NULL, ids = unknown)
        ))
      }
      found
    },
    .package = "opengwasr",
    .env = env
  )
  state
}

# What local_fake_opengwasr() puts in place of og_api(): a fake Source, which records its LD resource
# and the Source it inherits from (a real one, made before, or a fake one). As opengwasr's, an
# inherited Source's LD resource is kept unless `ld` is given.
fake_og_api <- function(..., ld = NULL, inherit = NULL) {
  if (missing(ld) && !is.null(inherit)) {
    ld <- opengwasr::og_ld_resource(inherit)
  }
  structure(list(ld = ld, inherit = inherit), class = "fake_source")
}

# opengwasr::og_ld_resource() reads the LD Resource Registry from the API for an API Source that has an
# LD resource, so tests that must not reach an API read the `ld` it was made with instead.
real_og_ld_resource <- opengwasr::og_ld_resource
fake_og_ld_resource <- function(src) {
  if (inherits(src, "fake_source") || inherits(src, "og_api_source")) src$ld else real_og_ld_resource(src)
}

# Only og_ld_resource() replaced, for tests that make an API Source (api_source()) with no API behind it.
local_fake_ld_resource <- function(env = parent.frame()) {
  testthat::local_mocked_bindings(og_ld_resource = fake_og_ld_resource, .package = "opengwasr", .env = env)
}

calls_to <- function(state, fn) Filter(function(x) x$fn == fn, state$calls)

# What og_clump() answers: the rows of `data` named in `keep` (by row of the data it is given, so
# the default keeps the first row of every window of 1 Mb), with its clumping columns; and what
# og_ld_matrix() answers: an og_ld_matrix named by ALID.
local_fake_ld <- function(keep = NULL, env = parent.frame()) {
  state <- new.env()
  state$calls <- list()
  testthat::local_mocked_bindings(
    og_ld_resource = fake_og_ld_resource,
    og_clump = function(src, data, r2 = NULL, kb = NULL, by_analysis = TRUE) {
      state$calls[[length(state$calls) + 1]] <- list(
        fn = "og_clump",
        src = src,
        data = data,
        r2 = r2,
        kb = kb,
        by_analysis = by_analysis
      )
      rows <- if (identical(keep, "all")) {
        seq_len(nrow(data))
      } else if (is.null(keep)) {
        seq(1, nrow(data), by = 2)
      } else {
        keep
      }
      out <- data[rows, , drop = FALSE]
      out$clump_ld <- "hgdp1kgp-v2-EUR-k10"
      out$clump_ld_choice <- "matched"
      out$clump_r2 <- r2 %||% 0.0319
      out$clump_kb <- kb %||% 10000
      out$clump_size <- 2L
      out
    },
    og_ld_matrix = function(src, variants, fill = NULL) {
      state$calls[[length(state$calls) + 1]] <- list(
        fn = "og_ld_matrix",
        src = src,
        variants = variants,
        fill = fill
      )
      m <- diag(length(variants))
      dimnames(m) <- list(variants, variants)
      structure(
        m,
        class = c("og_ld_matrix", "matrix", "array"),
        og_provenance = list(ld = "hgdp1kgp-v2-EUR-k10")
      )
    },
    .package = "opengwasr",
    .env = env
  )
  state
}

# The CPRA of each instrument, from the recorded top hits (a CPRA is its own).
cpra_of <- function(snp) {
  hits <- fixture("tophits-bmi")
  ifelse(snp %in% hits$rsid, hits$cpra[match(snp, hits$rsid)], snp)
}

# #28: nothing in the PLINK path calls the API, so it works with no credentials and no Source.
local_no_credentials <- function(env = parent.frame()) {
  withr::local_envvar(
    OPENGWAS_URL = NA,
    OPENGWAS_DEV_KEY = NA,
    OPENGWAS_DEV_USER = NA,
    OPENGWAS_JWT = NA,
    .local_envir = env
  )
  withr::local_options(opengwasr.url = NULL, .local_envir = env)
}

# opengwasr warns that LD from a PLINK Reference is unadjusted for population structure
# (`opengwasr_plink_unadjusted`), once per session per reference: rlang's `.frequency = "once"`, with
# the reference's normalised path as its id. A test that runs PLINK expects that warning at its own
# first PLINK call, after resetting rlang's record of it, so it neither depends on which tests ran
# before nor leaks the warning into them.
expect_plink_warning <- function(object, bfile) {
  path <- file.path(normalizePath(dirname(bfile), winslash = "/", mustWork = FALSE), basename(bfile))
  rlang::reset_warning_verbosity(path)
  expect_warning(object, class = "opengwasr_plink_unadjusted")
}

# --- Local Source ---------------------------------------------------------------------------------

# opengwasr's example Store Release, from its 0.4.0 bundle (`inst/stores`): `dense_c`, the Reference-
# Completed release of GWAS Store `contract`, with Analyses `contract:a`, `contract:b` and `contract:c`
# (and `contract:c` holds no Imputed Associations). The other releases of the bundle are of the same
# GWAS Store, which a Local Source holds one release of, so tests that need them name each by path.
example_releases <- function() file.path(system.file("stores", package = "opengwasr"), "dense_c")
# Its variants: every CPRA of the release, and the rsID of those that have one.
example_variants <- function() {
  utils::read.delim(
    gzfile(file.path(example_releases(), "variants.tsv.gz")),
    colClasses = "character",
    na.strings = c("", ".")
  )
}
example_bfile <- function() file.path(system.file("plink", package = "opengwasr"), "ref")

# As opengwasr's own: the local tests need a Python with ogquery named by RETICULATE_PYTHON, and
# never set Python up themselves.
skip_if_no_local <- function() {
  skip_on_cran()
  skip_if_not_installed("reticulate")
  has_local <- "og_local" %in% getNamespaceExports("opengwasr")
  if (!has_local || !nzchar(system.file("stores", package = "opengwasr"))) {
    skip("This opengwasr has no Local Source, or no example Store Releases.")
  }
  if (!nzchar(Sys.getenv("RETICULATE_PYTHON"))) {
    skip("RETICULATE_PYTHON isn't set; local tests never set Python up themselves.")
  }
  if (is.null(example_local())) skip("The Python in RETICULATE_PYTHON has no ogquery.")
  invisible()
}

skip_if_no_local_plink <- function() {
  skip_if_no_local()
  if (is.null(example_local(plink = TRUE))) {
    skip("No PLINK binary found (genetics.binaRies, or plink on the PATH).")
  }
  invisible()
}

# A Local Source over the example Store Releases, with the example PLINK Reference as its LD resource
# (`plink = TRUE`) or with none, opened once per test process; NULL where it can't be opened (no
# ogquery, or no PLINK binary).
example_local <- local({
  opened <- list()
  function(plink = FALSE) {
    key <- if (plink) "plink" else "none"
    if (!key %in% names(opened)) {
      opened[key] <<- list(tryCatch(
        if (plink) {
          opengwasr::og_local(example_releases(), bfile = example_bfile())
        } else {
          opengwasr::og_local(example_releases())
        },
        opengwasr_local_unavailable = function(e) NULL,
        opengwasr_plink_not_found = function(e) NULL
      ))
    }
    opened[[key]]
  }
})

# --- The Source's LD resource (ADR 0006) ------------------------------------------------------------

# A real API Source, made with placeholder credentials: making one calls nothing. Make it before
# local_fake_opengwasr(), which replaces og_api().
api_source <- function(ld = NULL) {
  withr::with_envvar(
    c(OPENGWAS_URL = "https://api.opengwas.invalid", OPENGWAS_DEV_KEY = "test-key"),
    opengwasr::og_api(ld = ld)
  )
}

# The LD that opengwasr uses for a call given the Source `src` (ADR 0006): the Source's LD resource
# (an API Source's `ld` as it was given, a Local Source's PLINK Reference), else (NULL) each
# Analysis's Assigned Ancestry.
ld_used <- function(src) fake_og_ld_resource(src)

# Variants of the release with an Imputed Association in `contract:a` (32 of the first 300).
some_cpras <- function(n = 300) example_variants()$cpra[seq_len(n)]
read_bim_rsids <- function() utils::read.table(paste0(example_bfile(), ".bim"), stringsAsFactors = FALSE)$V2
real_og_clump <- opengwasr::og_clump

# BMI (per SD) instruments and their coronary artery disease (log odds) Associations, 4 of them
# Imputed, put through harmonise_data() and mr().
bmi_cad <- function() {
  local_fake_opengwasr(env = parent.frame())
  exp_dat <- extract_instruments("ukb-b-19953")
  out_dat <- suppressMessages(extract_outcome_data(exp_dat$SNP, "ebi-a-GCST003116"))
  list(exp = exp_dat, out = out_dat)
}

