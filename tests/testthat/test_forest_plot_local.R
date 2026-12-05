local_forest_plot_results <- function() {
  data.frame(
    exposure = "Simulated exposure",
    outcome = "Simulated outcome",
    id.outcome = "local-id",
    nsnp = 7L,
    method = "Inverse variance weighted",
    b = 0,
    se = 1 / 1.96,
    pval = 0.001
  )
}

test_that("forest plots report the metadata needed for local outcome IDs", {
  local_mocked_bindings(
    available_outcomes = function() {
      data.frame(
        id = "remote-id",
        trait = "OpenGWAS trait",
        subcategory = "Other",
        sample_size = 500L,
        nsnp = 5L
      )
    }
  )
  results <- local_forest_plot_results()
  formatted <- expect_no_warning(format_mr_results(results))
  expect_s3_class(formatted, "data.frame")
  expect_equal(nrow(formatted), 0L)

  expect_no_warning(expect_error(
    forest_plot(results),
    "For local outcomes, set ao_slc = FALSE and supply sample_size and subcategory",
    fixed = TRUE
  ))
})

test_that("forest plots use supplied local metadata without consulting OpenGWAS", {
  local_mocked_bindings(
    available_outcomes = function() stop("Unexpected OpenGWAS request")
  )
  results <- local_forest_plot_results()
  results$subcategory <- "Local data"
  results$sample_size <- 800L

  formatted <- format_mr_results(results, ao_slc = FALSE)
  expect_equal(formatted$outcome, "Simulated outcome")
  expect_equal(formatted$sample_size, 800L)
  expect_s3_class(forest_plot(results, ao_slc = FALSE, xlim = c(-1, 1)), "ggplot")

  expect_error(
    forest_plot(results, ao_slc = FALSE, multi_snp_method = "Absent"),
    "Check the selected MR methods",
    fixed = TRUE
  )
})
