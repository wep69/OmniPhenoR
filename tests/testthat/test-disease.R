test_that("explicit masks reproduce known disease severity", {
  leaf <- matrix(TRUE,10,10); lesion <- matrix(FALSE,10,10); lesion[1:2,] <- TRUE
  d <- pheno_disease(leaf_mask=leaf,lesion_mask=lesion)
  expect_equal(d$summary$severity_percent,20)
  expect_equal(d$summary$healthy_area_px,80)
})

test_that("lesions are always constrained to leaf mask", {
  leaf <- matrix(FALSE,10,10); leaf[3:8,3:8] <- TRUE
  lesion <- matrix(TRUE,10,10)
  d <- pheno_disease(leaf_mask=leaf,lesion_mask=lesion)
  expect_equal(d$summary$lesion_area_px,d$summary$leaf_area_px)
  expect_equal(d$summary$severity_percent,100)
})
