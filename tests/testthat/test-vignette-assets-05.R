test_that("0.5.0 frozen documentation fixtures are readable", {
  expect_true(nrow(pheno_example_result("v05_manifest_example")) >= 3)
  expect_true(nrow(pheno_example_result("v05_miappe_example")) >= 3)
  if (requireNamespace("jsonlite", quietly = TRUE)) {
    x <- pheno_example_result("v05_brapi_fixture")
    expect_true("study" %in% names(x))
  }
  v <- pheno_vignettes()
  expect_true(nrow(v) >= 43)
  expect_true(any(grepl("v42", v$artifact_id)))
})
