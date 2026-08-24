test_that("uncertainty orders confident and ambiguous probabilities", {
  expect_lt(pheno_uncertainty(c(.99,.01)), pheno_uncertainty(c(.5,.5)))
  md <- pheno_validation_data("ml")
  expect_lt(mean(pheno_uncertainty(md$probability)), mean(pheno_uncertainty(md$ambiguous_probability)))
})

test_that("probability calibration returns finite diagnostics", {
  z <- pheno_probability_calibration(c(0,1,1,0),c(.1,.8,.7,.2),bins=2)
  expect_true(all(is.finite(unlist(z$metrics))))
  expect_equal(sum(z$calibration$n),4)
})

test_that("segmentation metrics recognize perfect masks", {
  m <- pheno_data("leaf_mask")
  z <- pheno_segmentation_metrics(m,m)
  expect_equal(z$iou,1)
  expect_equal(z$dice,1)
  cmp <- pheno_compare_segmentation(m,perfect=m,phenotype_fun=mean)
  expect_equal(cmp$phenotype_bias,0)
})
