test_that("lm repeated fallback preserves subject term", {
  d <- subset(pheno_data("growth_series"),trait=="leaf_area")
  m <- pheno_repeated(d,"value","day","treatment","plant_id",engine="lm")
  expect_s3_class(m,"pheno_repeated_fit")
  expect_equal(m$engine,"lm")
  expect_equal(m$subject,"plant_id")
})

test_that("correlation registry exposes AR1 and CAR1", {
  z <- pheno_correlation_structures()
  expect_true(all(c("ar1","car1") %in% z$name))
  expect_equal(nrow(z),6)
})

test_that("repeated model comparison returns ICs", {
  d <- subset(pheno_data("growth_series"),trait=="leaf_area")
  a <- pheno_repeated(d,"value","day","treatment","plant_id",engine="lm")
  b <- pheno_repeated(d,"value","day",subject="plant_id",engine="lm")
  z <- pheno_repeated_compare(a,b)
  expect_equal(nrow(z),2)
  expect_true(all(is.finite(z$AIC)))
})

test_that("observed time contrasts return treatment means", {
  d <- subset(pheno_data("growth_series"),trait=="leaf_area")
  z <- pheno_time_contrasts(d,"value","day","treatment",at=c(14,28))
  expect_true(all(c(14,28) %in% z$means$time))
  expect_true(nrow(z$contrasts)>0)
})

test_that("curve comparison produces dynamic summaries", {
  d <- subset(pheno_data("growth_series"),trait=="leaf_area")
  z <- pheno_curve_compare(d,"value","day","treatment",subject="plant_id")
  expect_equal(nrow(z),12)
  expect_true(all(z$auc>0))
})
