test_that("BrAPI is dry-run and offline by default", {
  c <- pheno_brapi("https://example.org",version="2.1")
  expect_equal(pheno_brapi_status(c)$version,"2.1")
  req <- pheno_brapi_call(c,"/brapi/v2/studies")
  expect_s3_class(req,"pheno_brapi_request")
  expect_match(req$url,"/brapi/v2/studies")
  expect_true(nrow(pheno_brapi_capabilities())>=9)
})

test_that("BrAPI import/export maps canonical entities", {
  e <- pheno_experiment("S1","Trial")
  e <- pheno_register(e,"variable",pheno_variable("v","height","ruler","continuous","cm"))
  x <- pheno_brapi_export(e)
  expect_equal(x$study$studyDbId,"S1")
  expect_equal(nrow(x$observationVariables),1)
  z <- pheno_brapi_import(x)
  expect_s3_class(z,"pheno_experiment")
})
