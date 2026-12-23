# opengwasr's fake Data API, vendored for tests

These files are **opengwasr's** (https://github.com/opengwas/opengwasr), copied from its tests at
commit `db8ea17` (see `SOURCE`). They are licensed under the **GPL-3.0** (`LICENSE`, `COPYRIGHT`), not
under TwoSampleMR's MIT licence. They are vendored for TwoSampleMR's tests only, until opengwasr offers
its fake Data API for other packages to use (opengwas/opengwasr#89), when this directory goes.

They are listed in `.Rbuildignore`, with `tests/testthat/helper-opengwasr-fake.R` that loads them, so
**they are not in the built package**. The tests that use them skip in `R CMD check` from the tarball,
and run under `devtools::test()` and in a checkout.
