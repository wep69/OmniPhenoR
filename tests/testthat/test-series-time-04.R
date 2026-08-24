test_that("pheno_series preserves identity metadata", {
  d <- pheno_data("growth_series")
  s <- pheno_series(d,"plant_id","day","trait","value",group=c("treatment","block"))
  expect_s3_class(s,"pheno_series")
  expect_equal(nrow(s),nrow(d))
  expect_equal(attr(s,"pheno_series_columns")$id,"plant_id")
})

test_that("series validation detects valid teaching data", {
  s <- pheno_series(pheno_data("growth_series"),"plant_id","day","trait","value")
  v <- pheno_series_validate(s)
  expect_true(all(v$pass))
  expect_equal(nrow(v),4)
})

test_that("series validation detects duplicates", {
  d <- pheno_data("growth_series"); d <- rbind(d,d[1,])
  s <- pheno_series(d,"plant_id","day","trait","value")
  v <- pheno_series_validate(s)
  expect_false(v$pass[v$check=="duplicate subject-time-trait"])
  expect_true(pheno_series_validate(s,allow_duplicates=TRUE)$pass[1])
})

test_that("quality control flags duplicates and missing values", {
  d <- pheno_data("growth_series"); d$value[2] <- NA; d <- rbind(d,d[1,])
  s <- pheno_series(d,"plant_id","day","trait","value")
  q <- pheno_series_qc(s)
  expect_true(any(q$quality_flag=="missing"))
  expect_true(any(q$quality_flag=="duplicate"))
  expect_s3_class(q,"pheno_series")
})

test_that("time alignment creates requested grid", {
  d <- subset(pheno_data("growth_series"),plant_id %in% c("P01","P02") & trait=="leaf_area")
  s <- pheno_series(d,"plant_id","day","trait","value")
  a <- pheno_time_align(s,grid=seq(0,28,by=2))
  expect_s3_class(a,"pheno_series")
  expect_true(all(seq(0,28,by=2) %in% a$day))
  expect_equal(length(unique(a$day)),15)
})

test_that("time origins are explicit", {
  s <- pheno_series(pheno_data("growth_series"),"plant_id","day","trait","value")
  z <- pheno_set_time_origin(s,7,"after_treatment")
  expect_equal(z$after_treatment,z$day-7)
  expect_equal(attr(z,"time_origin")$new_time,"after_treatment")
})

test_that("thermal time is nonnegative and cumulative", {
  w <- pheno_data("weather_series")
  z <- pheno_thermal_time(w,"tmin","tmax",base=10,by="environment")
  expect_true(all(z$gdd>=0))
  expect_true(all(diff(z$thermal_time[z$environment=="E1"])>=0))
  expect_equal(attr(z,"thermal_time")$base,10)
})
