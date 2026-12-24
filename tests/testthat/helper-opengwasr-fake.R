# opengwasr's fake Data API, started with opengwasr::og_fake_api() (opengwas/opengwasr#89), so that
# align_data() can be tested through the real opengwasr client over HTTP, nothing mocked. The fake
# answers /api/align with ogquery's recorded answers for opengwasr's align-table.csv, which opengwasr
# installs in system.file("fake-api", package = "opengwasr").

skip_if_no_fake_api <- function() {
  skip_on_cran()
  if (!"og_fake_api" %in% getNamespaceExports("opengwasr")) {
    skip("This opengwasr has no og_fake_api(): install the opengwasr commit DESCRIPTION's Remotes pins.")
  }
  for (pkg in c("webfakes", "callr", "withr")) {
    if (!requireNamespace(pkg, quietly = TRUE)) skip(paste0("The fake Data API needs {", pkg, "}."))
  }
  invisible()
}

# Start the fake and return a list with `$url` and `$key`. It lasts until `env` finishes.
local_fake_api <- function(env = parent.frame()) {
  skip_if_no_fake_api()
  fake <- opengwasr::og_fake_api(env = env)
  list(url = fake$url(), key = fake$key)
}

# Run `code` with the settings that make opengwasr's `og_api()` talk to the fake. The option is set
# too, because `options(opengwasr.url)` takes precedence over OPENGWAS_URL.
with_fake_api <- function(fake, code) {
  withr::with_options(list(opengwasr.url = fake$url), withr::with_envvar(
    c(OPENGWAS_URL = fake$url, OPENGWAS_DEV_KEY = fake$key, OPENGWAS_DEV_USER = NA, OPENGWAS_JWT = NA),
    code
  ))
}

# opengwasr's align-table.csv, whose rows the fake can answer, as rows of a user's exposure or
# outcome data (alleles as the user spells them) with ogquery's answers.
fake_align_rows <- function() {
  dir <- system.file("fake-api", package = "opengwasr")
  list(
    table = utils::read.csv(file.path(dir, "align-table.csv"), stringsAsFactors = FALSE, na.strings = ""),
    expected = utils::read.csv(file.path(dir, "align-expected.csv"), stringsAsFactors = FALSE,
                               na.strings = "", colClasses = c(effect_is_alt = "logical"))
  )
}
