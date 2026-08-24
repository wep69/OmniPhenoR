test_that("instances preserve masks and traits", {
  a<-matrix(FALSE,20,20);a[2:8,3:10]<-TRUE
  b<-matrix(FALSE,20,20);b[11:18,12:19]<-TRUE
  z<-pheno_instances(list(a,b),c("leaf","leaf"),c(.9,.8))
  expect_s3_class(z,"pheno_instances")
  expect_equal(length(z$masks),2)
  expect_equal(z$data$area_px,c(sum(a),sum(b)))
})

test_that("instance morphology integrates with existing API", {
  a<-matrix(FALSE,20,20);a[2:8,3:10]<-TRUE
  z<-pheno_morphology(pheno_instances(list(a),"leaf",.9))
  expect_equal(nrow(z),1)
  expect_equal(z$class,"leaf")
  expect_true(z$area_px>0)
})

test_that("instance disease severity is known", {
  leaf<-matrix(FALSE,20,20);leaf[1:10,1:10]<-TRUE
  les<-matrix(FALSE,20,20);les[1:5,1:10]<-TRUE
  z<-pheno_disease_instances(pheno_instances(list(leaf),"leaf",1),pheno_instances(list(les),"lesion",1))
  expect_equal(z$severity_percent,50)
})

test_that("empty instance predictions are canonical and composable", {
  x <- pheno_instances(list(), image_id = "empty", image_size = c(20, 30))
  expect_s3_class(x, "pheno_instances")
  expect_equal(nrow(x$data), 0)
  expect_equal(length(x$masks), 0)
  expect_equal(x$image_size, c(20, 30))
  expect_equal(nrow(pheno_morphology(x)), 0)
  merged <- pheno_merge_instances(x, x)
  expect_s3_class(merged, "pheno_instances")
  expect_equal(nrow(merged$data), 0)
})
