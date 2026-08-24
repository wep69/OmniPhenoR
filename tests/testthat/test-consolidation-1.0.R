
test_that("1.0 contains the union of public API generations", {
  expected <- read.csv(system.file("metadata","api_compatibility_1.0.csv",
                                   package="OmniPhenoR"), stringsAsFactors=FALSE)
  expect_true(all(expected[["function"]] %in% getNamespaceExports("OmniPhenoR")))
})

test_that("0.5 unique temporal aliases coexist with the richer 0.4 API", {
  expect_equal(pheno_gdd(c(8,12),c(20,24),base=10,cumulative=FALSE),c(4,8))
  expect_equal(pheno_audpc(c(0,1,2),c(0,10,20)),20)
  expect_equal(pheno_curve_distance(1:5,1:5),0)
  expect_equal(nrow(pheno_interpolate(c(0,2),c(1,3),0:2)),3)
})

test_that("0.4 longitudinal entry points restored after 0.5 regression", {
  restored <- c("pheno_correlation_structures","pheno_curve_compare","pheno_event",
                "pheno_event_response","pheno_growth","pheno_model_diagnostics",
                "pheno_phenology","pheno_series_qc")
  expect_true(all(restored %in% getNamespaceExports("OmniPhenoR")))
})
