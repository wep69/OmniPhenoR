test_that("event object stores experimental interventions", {
  e <- pheno_event(c("stress","rewater"),c(14,24),type=c("stress","recovery"))
  expect_s3_class(e,"pheno_events")
  expect_equal(nrow(e),2)
  expect_equal(e$time,c(14,24))
})

test_that("event response returns plant summaries", {
  d <- pheno_data("drought_recovery")
  z <- pheno_event_response(d,"day","canopy_cover",14,group="plant_id")
  expect_equal(nrow(z),10)
  expect_true(all(is.finite(z$baseline)))
})

test_that("stress response identifies recovery", {
  d <- subset(pheno_data("drought_recovery"),treatment=="stress")
  z <- pheno_stress_response(d,"day","canopy_cover",14,24,group="plant_id")
  expect_equal(nrow(z),5)
  expect_true(all(z$response<0))
  expect_true(all(is.finite(z$recovery_fraction)))
})
