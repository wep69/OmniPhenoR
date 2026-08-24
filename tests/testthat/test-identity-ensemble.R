test_that("identity linkage avoids duplicated identity keys", {
  d<-pheno_detection(data.frame(class="leaf",confidence=.9,xmin=1,ymin=1,xmax=5,ymax=5),image_id="i1")
  id<-pheno_identity("i1","study",plant_id="p1")
  z<-pheno_link_objects(d,id)
  expect_equal(z$plant_id,"p1")
})

test_that("trait aggregation respects biological unit", {
  z<-data.frame(plant_id=c("p1","p1","p2"),area=c(10,20,30))
  a<-pheno_aggregate_traits(z,"plant_id",traits="area",functions=c("mean","sum"))
  expect_equal(a$area_mean[a$plant_id=="p1"],15)
  expect_equal(a$area_sum[a$plant_id=="p1"],30)
})

test_that("mask ensemble returns probability and consensus", {
  m<-matrix(c(TRUE,FALSE,TRUE,FALSE),2)
  z<-pheno_ensemble(m,m)
  expect_s3_class(z,"pheno_prediction")
  expect_equal(z$mask,m)
})

test_that("cross-engine perfect segmentation is perfect", {
  m<-pheno_data("leaf_mask")
  z<-pheno_cross_engine_validate(m,a=m,b=m,type="segmentation")
  expect_true(all(z$dice==1))
})

test_that("trait aggregation handles missing numeric values", {
  z <- data.frame(plant_id=c("a","a","b"), area=c(10,12,20), severity=NA_real_)
  out <- pheno_aggregate_traits(z, "plant_id", traits="severity", functions=c("mean","min","max","sd"))
  expect_true(all(is.na(out$severity_mean)))
  expect_true(all(is.na(out$severity_min)))
  expect_true(all(is.na(out$severity_max)))
  expect_true(all(is.na(out$severity_sd)))
})
