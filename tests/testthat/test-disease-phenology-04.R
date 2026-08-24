test_that("disease progress summarizes each plant", {
  d <- pheno_data("disease_series")
  z <- pheno_disease_progress(d,"day","severity",group="plant_id")
  expect_equal(nrow(z),12)
  expect_true(all(z$audpc>=0))
  expect_true(all(z$max_severity<=100))
})

test_that("senescence locates post-peak decline", {
  z <- pheno_senescence(c(1,2,4,5,4,3,2),0:6)
  expect_equal(z$peak_time,3)
  expect_true(z$t50_senescence>=z$peak_time)
  expect_true(z$max_decline_rate<0)
})

test_that("phenology returns rising landmarks", {
  z <- pheno_phenology(c(1,2,4,8,10,9),0:5)
  expect_equal(z$peak_time,4)
  expect_true(z$rise_t10<=z$rise_t50)
  expect_true(z$rise_t50<=z$rise_t90)
})

test_that("native changepoint finds strong shift", {
  z <- pheno_changepoints(c(rep(1,5),rep(5,5)),1:10,method="mean")
  expect_true(z$index %in% 4:6)
  expect_true(z$time %in% 4:6)
  expect_equal(z$method,"mean")
})

test_that("temporal outlier score flags large spike", {
  z <- pheno_time_outliers(data.frame(day=1:9,value=c(1,2,3,4,30,6,7,8,9)),"day","value",threshold=2)
  expect_true(z$outlier[5])
  expect_equal(nrow(z),9)
})
