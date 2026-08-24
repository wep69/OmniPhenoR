test_that("cluster bootstrap resamples biological subjects", {
  d <- subset(pheno_data("growth_series"),trait=="leaf_area")
  stat <- function(z)c(mean=mean(z$value),max=max(z$value))
  b <- pheno_time_bootstrap(d,"plant_id",stat,R=10,seed=1)
  expect_equal(nrow(b$replicates),10)
  expect_equal(ncol(b$replicates),2)
  expect_equal(nrow(b$interval),2)
})

test_that("sampling sensitivity quantifies thinning error", {
  d <- subset(pheno_data("growth_series"),trait=="leaf_area")
  z <- pheno_sampling_sensitivity(d,"day","value","plant_id",every=c(2,3),metric="auc")
  expect_equal(nrow(z),24)
  expect_true(all(z$metric=="auc"))
  expect_true(all(is.finite(z$full)))
})

test_that("tidy dynamic table is one row per subject", {
  d <- pheno_data("growth_series")
  z <- pheno_tidy(d,"plant_id","day","value","trait")
  expect_equal(nrow(z),12)
  expect_true("leaf_area_auc" %in% names(z))
  expect_true("green_fraction_maximum" %in% names(z))
})

test_that("plot series creates ggplot", {
  d <- subset(pheno_data("growth_series"),trait=="leaf_area")
  p <- pheno_plot_series(d,"day","value","plant_id","treatment")
  expect_s3_class(p,"ggplot")
})
