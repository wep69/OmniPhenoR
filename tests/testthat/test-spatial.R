test_that("spatial trait linkage preserves IDs", {
  skip_if_not_installed("sf")
  g <- sf::st_as_sf(data.frame(id=1:3,x=1:3,y=1:3),coords=c("x","y"))
  z <- pheno_spatialize(data.frame(id=1:3,area=c(10,20,30)),g,"id")
  expect_equal(z$area,c(10,20,30))
})

test_that("spatial extraction delegates correctly to terra", {
  skip_if_not_installed("terra")
  r <- terra::rast(nrows=4,ncols=4); terra::values(r) <- 1:16
  p <- terra::as.polygons(terra::ext(r))
  z <- pheno_spatial_extract(r,p)
  expect_equal(nrow(z),1)
  expect_equal(z[[2]],mean(1:16))
})
