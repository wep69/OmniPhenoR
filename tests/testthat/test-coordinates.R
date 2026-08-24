test_that("coordinate conversion round trips", {
  d<-pheno_detection(data.frame(class="leaf",confidence=.9,xmin=10,ymin=20,xmax=50,ymax=60),image_size=c(100,100))
  n<-pheno_coordinates(d,100,100,"normalized_xy")
  p<-pheno_coordinates(n,100,100,"pixel_xy")
  expect_equal(as.numeric(p$data[1,c("xmin","ymin","xmax","ymax")]),c(10,20,50,60),tolerance=1e-8)
})

test_that("bbox clipping is explicit", {
  z<-pheno_bbox(data.frame(xmin=-1,ymin=-1,xmax=11,ymax=12),width=10,height=10,clip=TRUE)
  expect_equal(z$xmin,0);expect_equal(z$ymax,10)
})
