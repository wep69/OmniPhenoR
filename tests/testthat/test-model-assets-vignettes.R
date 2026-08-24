test_that("pretrained registry bundles no third party weights", {
  z<-pheno_pretrained_models()
  expect_false(any(z$bundled))
  expect_false(any(z$available))
})

test_that("model cache creation is explicit", {
  d<-file.path(tempdir(),paste0("omniphenor-cache-",sample.int(1e6,1)))
  p<-pheno_model_cache(d,create=FALSE);expect_false(dir.exists(d))
  pheno_model_cache(d,create=TRUE);expect_true(dir.exists(d));unlink(d,recursive=TRUE)
})

test_that("frozen vignette examples are loadable from source tree", {
  z<-pheno_example_result("mock_yolo_leaf_detection")
  expect_true(is.data.frame(z))
  expect_true(all(c("class","confidence","xmin","ymin","xmax","ymax") %in% names(z)))
})
