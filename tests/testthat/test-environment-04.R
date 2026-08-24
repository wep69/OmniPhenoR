test_that("weather exact join adds environmental variables", {
  p <- subset(pheno_data("growth_series"),trait=="leaf_area")
  w <- pheno_data("weather_series")
  z <- pheno_weather_join(p,w,"day","day",by="environment")
  expect_true(all(c("tmean","rain","vpd") %in% names(z)))
  expect_equal(nrow(z),nrow(p))
})

test_that("environment windows add named summaries", {
  w <- subset(pheno_data("weather_series"),environment=="E1")
  z <- pheno_environment_window(w,"day",c("tmean","rain"),window=7,functions=c("mean","sum"))
  expect_true("tmean_mean_w7" %in% names(z))
  expect_true("rain_sum_w7" %in% names(z))
  expect_equal(nrow(z),nrow(w))
})

test_that("thermal time works by environment", {
  w <- pheno_data("weather_series")
  z <- pheno_thermal_time(w,"tmin","tmax",base=10,by="environment")
  last <- aggregate(thermal_time~environment,z,tail,1)
  expect_equal(nrow(last),2)
  expect_true(all(last$thermal_time>0))
})

test_that("nearest weather join preserves Date columns", {
  p <- subset(pheno_data("growth_series"), trait == "leaf_area")[1:4, ]
  w <- pheno_data("weather_series")
  z <- pheno_weather_join(p, w, "day", "day", by = "environment", method = "nearest")
  expect_s3_class(z$date, "Date")
  expect_true(all(is.finite(z$tmean)))
})

test_that("environment windows reject unknown or nonnumeric variables", {
  w <- subset(pheno_data("weather_series"), environment == "E1")
  expect_error(pheno_environment_window(w, "day", "unknown", window = 3), "not found")
  expect_error(pheno_environment_window(w, "day", "environment", window = 3), "numeric")
})
