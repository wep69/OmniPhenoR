test_that("multiscale texture exposes explicit scale", {
  z <- pheno_texture_multiscale(pheno_data("leaf_gray"),scales=c(1,2),methods="first_order")
  expect_s3_class(z,"pheno_texture_multiscale")
  expect_true(all(c(1,2) %in% z$features$scale))
})

test_that("texture grid returns spatial coordinates", {
  z <- pheno_texture_grid(pheno_data("leaf_gray"),window=32,step=32,methods="first_order")
  expect_true(nrow(z)>0)
  expect_true(all(c("row_start","row_end","col_start","col_end") %in% names(z)))
})

test_that("texture stability and comparison are deterministic", {
  x <- pheno_data("leaf_gray")
  s <- pheno_texture_stability(x,methods="first_order",rotations=c(0,90),scales=1)
  expect_true(nrow(s$summary)>0)
  c <- pheno_texture_compare(x,x,methods="first_order")
  expect_equal(c$metrics$rmse,0,tolerance=1e-12)
})


test_that("GLCM texture grid tolerates window-specific undefined features", {
  g <- pheno_texture_grid(pheno_data("leaf_gray"), window = 32, step = 24,
                          methods = "glcm", levels = 8)
  expect_s3_class(g, "tbl_df")
  expect_gt(nrow(g), 0)
  expect_true(all(c("row_start", "col_start") %in% names(g)))
})
