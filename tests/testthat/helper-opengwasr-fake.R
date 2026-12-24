# opengwasr's fake Data API, vendored in fixtures/opengwasr-fake (see SOURCE there), so that
# align_data() can be tested through the real opengwasr client over HTTP, nothing mocked. The fake
# answers /api/align with ogquery's recorded answers for opengwasr's align-table.csv.

fake_align_deps <- c("webfakes", "jsonlite", "rlang", "httr2", "withr")

skip_if_no_fake_api <- function() {
  skip_on_cran()
  for (pkg in fake_align_deps) {
    if (!requireNamespace(pkg, quietly = TRUE)) skip(paste0("The fake Data API needs {", pkg, "}."))
  }
  invisible()
}

# Start the fake (in process: httr2 requests to its URL are answered by its handlers) and return a
# list with `$url`, `$key` and `$env`. It lasts until `env` finishes. Set OPENGWAS_URL and the key
# with `withr` where a Source is made (see `with_fake_api()`).
local_fake_api <- function(env = parent.frame()) {
  skip_if_no_fake_api()
  fake_env <- new.env(parent = globalenv())
  fake_env$fake_dir <- normalizePath(testthat::test_path("fixtures", "opengwasr-fake"))
  sys.source(file.path(fake_env$fake_dir, "helper-fake-api.R"), fake_env)
  fake <- fake_env$local_fake_api(env = env)
  list(url = fake$url(), key = fake_env$fake_key, env = fake_env)
}

# Run `code` with the environment variables that make opengwasr's `og_api()` talk to the fake.
with_fake_api <- function(fake, code) {
  withr::with_envvar(
    c(OPENGWAS_URL = fake$url, OPENGWAS_DEV_KEY = fake$key, OPENGWAS_DEV_USER = NA, OPENGWAS_JWT = NA),
    code
  )
}

# opengwasr's align-table.csv, whose rows the fake can answer, as rows of a user's exposure or
# outcome data (alleles as the user spells them) with ogquery's answers.
fake_align_rows <- function() {
  dir <- testthat::test_path("fixtures", "opengwasr-fake")
  list(
    table = utils::read.csv(file.path(dir, "align-table.csv"), stringsAsFactors = FALSE, na.strings = ""),
    expected = utils::read.csv(file.path(dir, "align-expected.csv"), stringsAsFactors = FALSE,
                               na.strings = "", colClasses = c(effect_is_alt = "logical"))
  )
}
