test_that("function model segmentation retains probabilities and provenance", {
  img <- pheno_data("leaf_rgb")
  truth <- pheno_data("leaf_mask")
  mock <- function(z) matrix(as.numeric(truth), nrow(truth), ncol(truth))
  p <- pheno_segment_dl(img,mock,classes=c("background","leaf"),qc=FALSE)
  expect_s3_class(p,"pheno_prediction")
  expect_equal(dim(p$probability),c(nrow(truth),ncol(truth),2))
  expect_equal(p$mask,truth,ignore_attr=TRUE)
  expect_equal(p$engine,"function")
})

test_that("unified segmentation preserves native default and supports model predictions", {
  img <- pheno_data("leaf_rgb")
  old <- pheno_segment(img,"ExG")
  expect_s3_class(old,"pheno_mask")
  mock <- function(z) matrix(.8,dim(z)[1],dim(z)[2])
  p <- pheno_segment(img,engine="auto",model=mock,return="prediction")
  expect_s3_class(p,"pheno_prediction")
  expect_true(all(p$mask))
  expect_match(p$provenance$engine_reason,"model supplied")
})

test_that("function classification returns named probabilities", {
  p <- pheno_classify_dl(pheno_data("leaf_rgb"),function(z)c(.2,.8),
                         classes=c("healthy","diseased"),qc=FALSE)
  expect_equal(p$prediction,"diseased")
  expect_equal(sum(p$probability),1,tolerance=1e-12)
  expect_equal(names(p$probability),c("healthy","diseased"))
})
