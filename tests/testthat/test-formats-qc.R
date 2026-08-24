test_that("YOLO round trip preserves boxes", {
  d<-pheno_detection(data.frame(class="leaf",confidence=1,xmin=10,ymin=20,xmax=50,ymax=60))
  y<-pheno_to_yolo(d,100,100,class_map="leaf")
  z<-pheno_from_yolo(y,100,100,"leaf")
  expect_equal(z$data$xmin,10,tolerance=1e-6)
  expect_equal(z$data$ymax,60,tolerance=1e-6)
})

test_that("COCO round trip preserves class and box", {
  d<-pheno_detection(data.frame(class="leaf",confidence=.9,xmin=10,ymin=20,xmax=50,ymax=60))
  co<-pheno_to_coco(d,1,100,100)
  z<-pheno_from_coco(co)
  expect_equal(z$data$class,"leaf")
  expect_equal(z$data$xmax,50)
})

test_that("annotation QC catches out of bounds boxes", {
  d<-pheno_detection(data.frame(class="leaf",confidence=.9,xmin=-1,ymin=0,xmax=12,ymax=5))
  q<-pheno_annotation_qc(d,image_width=10,image_height=10)
  expect_true(any(q$issue=="x_out_of_bounds"))
})

test_that("YOLO named class maps and empty COCO images round-trip safely", {
  d <- pheno_detection(data.frame(class="leaf", confidence=.9, xmin=10, ymin=20, xmax=50, ymax=60))
  line <- pheno_to_yolo(d, 100, 100, class_map=c(leaf=3L))
  expect_match(line, "^3 ")
  co <- list(
    images=list(list(id=1L,width=100,height=80)),
    categories=list(list(id=1L,name="leaf")),
    annotations=list()
  )
  empty <- pheno_from_coco(co)
  expect_s3_class(empty, "pheno_detection")
  expect_equal(nrow(empty$data), 0)
  expect_equal(unname(empty$image_size), c(80,100))
})
