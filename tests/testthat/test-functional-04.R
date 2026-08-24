test_that("functional matrix has one row per plant", {
  d <- subset(pheno_data("growth_series"),trait=="leaf_area")
  f <- pheno_functional(d,"plant_id","day","value")
  expect_s3_class(f,"pheno_functional")
  expect_equal(nrow(f$matrix),12)
  expect_equal(ncol(f$matrix),5)
})

test_that("FPCA returns subject scores", {
  d <- subset(pheno_data("growth_series"),trait=="leaf_area")
  fp <- pheno_fpca(pheno_functional(d,"plant_id","day","value"),2)
  expect_s3_class(fp,"pheno_fpca")
  expect_equal(nrow(fp$scores),12)
  expect_equal(length(fp$explained),2)
  expect_true(all(fp$explained>=0))
})

test_that("trajectory clustering assigns all subjects", {
  d <- subset(pheno_data("growth_series"),trait=="leaf_area")
  cl <- pheno_trajectory_cluster(pheno_functional(d,"plant_id","day","value"),centers=2)
  expect_equal(nrow(cl),12)
  expect_true(all(cl$cluster %in% 1:2))
})

test_that("time correlation matches traits by subject and time", {
  d <- pheno_data("growth_series")
  z <- pheno_time_cor(d,"plant_id","day","trait","value","leaf_area","green_fraction")
  expect_equal(z$n,60)
  expect_true(is.finite(z$correlation))
  expect_true(abs(z$correlation)<=1)
})
