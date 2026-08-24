test_that("PlantCV user adapter does not require Python", {
  mock<-function(z) pheno_data("leaf_mask")
  p<-pheno_plantcv_segment(pheno_data("leaf_rgb"),adapter=mock)
  expect_s3_class(p,"pheno_prediction")
  expect_equal(p$mask,pheno_data("leaf_mask"))
})

test_that("LeafMachine2 runner is dry-run by default", {
  z<-pheno_leafmachine_run(tempdir(),execute=FALSE)
  expect_false(z$execute)
  expect_match(z$args[1],"LeafMachine2.py")
})

test_that("custom model adapter works with detection", {
  a<-pheno_python_model(function(x)data.frame(class="leaf",confidence=.9,xmin=1,ymin=1,xmax=5,ymax=5),"object_detection")
  d<-pheno_detect(matrix(0,10,10),a)
  expect_s3_class(d,"pheno_detection")
})
