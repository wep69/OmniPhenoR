test_that("tiling and overlap merge are exact for unchanged tiles", {
  x <- pheno_data("leaf_gray")
  tt <- pheno_tile(x,32,overlap=8)
  expect_s3_class(tt,"pheno_tiles")
  y <- pheno_merge_tiles(tt)
  expect_equal(y,x,tolerance=1e-12)
})

test_that("logical masks reconstruct through tiling", {
  m <- pheno_data("leaf_mask")
  tt <- pheno_tile(m,32,overlap=8)
  z <- pheno_merge_tiles(tt,logical_output=TRUE)
  expect_equal(z,m)
})

test_that("tiled function prediction returns full-size probabilities", {
  img <- pheno_data("leaf_rgb")
  mock <- function(z) matrix(.8,dim(z)[1],dim(z)[2])
  p <- pheno_predict_tiles(img,mock,tile_size=c(48,64),overlap=8)
  expect_equal(dim(p$probability)[1:2],dim(img)[1:2])
  expect_true(all(p$mask))
})
