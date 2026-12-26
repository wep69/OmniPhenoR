test_that("connected components and morphology preserve known geometry", {
  m <- matrix(FALSE,20,20); m[6:15,6:15] <- TRUE
  z <- pheno_morphology(m, connectivity=4)
  expect_equal(z$area_px,100)
  expect_equal(z$perimeter_px,37.59,tolerance=0.05) # Crofton estimator, Fase 1
  expect_equal(z$bbox_width_px,10)
  expect_equal(z$bbox_height_px,10)
})

test_that("scale calibration propagates area and length", {
  m <- matrix(FALSE,20,20); m[6:15,6:15] <- TRUE
  sc <- pheno_calibrate_scale(100,50,"mm")
  z <- pheno_morphology(m,scale=sc,connectivity=4)
  expect_equal(z$area,25)
  expect_equal(z$perimeter,18.79,tolerance=0.05) # Crofton estimator, Fase 1
  expect_equal(attr(z,"physical_unit"),"mm")
})

test_that("segmentation returns a spatial mask after component filtering", {
  m <- pheno_segment(pheno_data("leaf_rgb"),"ExG",min_size=50)
  expect_equal(dim(m),c(96,128))
  expect_true(mean(m)>0.05 && mean(m)<0.5)
})
