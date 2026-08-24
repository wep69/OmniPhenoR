test_that("frozen validation suite passes", {
  v <- pheno_validate("all")
  expect_true(all(v$pass))
})

test_that("leaf area pipeline produces morphology", {
  p <- pheno_pipeline(pheno_data("leaf_rgb"),"leaf_area")
  expect_s3_class(p,"pheno_pipeline")
  expect_true("morphology" %in% names(p$results))
  expect_gt(nrow(p$results$morphology),0)
})

test_that("workflow registry is inspectable", {
  w <- pheno_workflow("leaf_texture")
  expect_s3_class(w,"pheno_workflow")
  expect_true("texture" %in% names(w$steps))
  expect_true("gabor" %in% w$steps$texture$methods)
})
