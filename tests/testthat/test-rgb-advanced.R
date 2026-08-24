test_that("RGB numerical validation is representation consistent", {
  z <- pheno_rgb_validate(c("ExG","NGRDI","GLI","VARI","TGI","CIVE"),tolerance=1e-9)
  expect_true(all(z$pass))
})

test_that("RGB comparison, correlation, and ranking return coherent structures", {
  img <- pheno_data("leaf_rgb"); m <- pheno_data("leaf_mask")
  c1 <- pheno_rgb_compare(img,c("ExG","GLI"),ifelse(m,"leaf","background"))
  expect_true(all(c("index","group","mean") %in% names(c1)))
  cm <- pheno_rgb_cor(img,c("ExG","NGRDI","GLI"),mask=m)
  expect_equal(dim(cm),c(3,3))
  rk <- pheno_rgb_rank(img,m,c("ExG","NGRDI","GLI","VARI"))
  expect_true(all(diff(rk$score) <= 0))
})
