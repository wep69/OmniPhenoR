test_that("count and trait metrics have expected zero-error values", {
  c<-pheno_count_metrics(c(1,2,3),c(1,2,3));expect_equal(c$mae,0);expect_equal(c$rmse,0)
  t<-pheno_trait_metrics(c(1,2,3),c(1,2,3));expect_equal(t$bias,0);expect_equal(t$ccc,1)
})

test_that("count and trait metrics handle zero denominators and missing pairs", {
  c0 <- pheno_count_metrics(c(0,0), c(0,1))
  expect_true(is.na(c0$relative_error))
  c1 <- pheno_count_metrics(c(1,NA), c(1,2))
  expect_equal(c1$n, 1)
  t0 <- pheno_trait_metrics(c(NA,NA), c(1,2))
  expect_equal(t0$n, 0)
  expect_true(is.na(t0$ccc))
})
