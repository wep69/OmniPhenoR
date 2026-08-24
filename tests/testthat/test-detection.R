test_that("canonical detections validate and summarize boxes", {
  d <- pheno_detection(data.frame(class=c("leaf","flower"),confidence=c(.9,.8),xmin=c(1,10),ymin=c(2,10),xmax=c(6,20),ymax=c(8,25)))
  expect_s3_class(d,"pheno_detection")
  expect_equal(nrow(d$data),2)
  expect_equal(d$data$bbox_width[1],5)
})

test_that("function detection adapter is canonical", {
  f <- function(x) data.frame(class="leaf",confidence=.95,xmin=1,ymin=1,xmax=5,ymax=5)
  d <- pheno_detect(matrix(0,10,10),f)
  expect_s3_class(d,"pheno_detection")
  expect_equal(d$data$class,"leaf")
})

test_that("NMS removes overlapping lower confidence boxes", {
  a <- pheno_detection(data.frame(class="leaf",confidence=.9,xmin=0,ymin=0,xmax=10,ymax=10))
  b <- pheno_detection(data.frame(class="leaf",confidence=.8,xmin=1,ymin=1,xmax=11,ymax=11))
  z <- pheno_merge_detections(a,b,iou_threshold=.5)
  expect_equal(nrow(z$data),1)
})

test_that("detection metrics match identical detections", {
  d <- pheno_detection(data.frame(class="leaf",confidence=1,xmin=0,ymin=0,xmax=10,ymax=10))
  m <- pheno_detection_metrics(d,d)$summary
  expect_equal(m$precision,1)
  expect_equal(m$recall,1)
  expect_equal(m$mean_iou,1)
})
