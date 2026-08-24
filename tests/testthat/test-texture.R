test_that("first-order descriptors recognize a constant image", {
  z <- pheno_first_order(matrix(1,16,16))
  expect_equal(z$variance,0)
  expect_equal(z$entropy,0)
  expect_equal(z$uniformity,1)
})

test_that("GLCM distinguishes constant and checkerboard textures", {
  const <- matrix(0,16,16)
  checker <- outer(1:16,1:16,function(i,j)(i+j)%%2)
  a <- pheno_glcm(const,levels=2,angles=0)
  b <- pheno_glcm(checker,levels=2,angles=0)
  expect_equal(a$contrast,0)
  expect_gt(b$contrast,a$contrast)
})

test_that("GLRLM detects longer horizontal than vertical runs", {
  z <- matrix(rep(rep(c(0,1),4), each=16),8,16,byrow=TRUE)
  x <- pheno_glrlm(z,levels=2,angles=c(0,90))
  expect_gt(x$LRE[x$angle==0],x$LRE[x$angle==90])
})

test_that("LBP, HOG, Gabor and multiscale families return finite descriptors", {
  g <- pheno_data("leaf_gray"); mask <- pheno_data("leaf_mask")
  expect_true(all(is.finite(pheno_lbp(g,mask=mask)$summary$entropy)))
  expect_true(all(is.finite(pheno_hog(g,mask=mask)$summary$total_gradient)))
  expect_true(all(is.finite(pheno_gabor(g,wavelengths=4,angles=c(0,90),mask=mask)$energy)))
  expect_true(all(is.finite(pheno_dwt(g,2)$summary$energy)))
  expect_true(all(is.finite(pheno_laws(g,mask=mask)$energy)))
  expect_true(all(is.finite(unlist(pheno_fft_texture(g)))))
})

test_that("unified texture API preserves method settings", {
  z <- pheno_texture(pheno_data("leaf_gray"),c("glcm","dwt"),levels=8,angles=c(0,90),dwt_levels=2)
  expect_s3_class(z,"pheno_texture")
  expect_equal(names(z$results),c("glcm","dwt"))
  expect_equal(z$settings$levels,8)
})
