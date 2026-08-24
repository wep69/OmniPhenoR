test_that("RGB catalog and canonical formulas are stable", {
  cat <- pheno_rgb_catalog()
  expect_equal(nrow(cat), 59)
  expect_true(all(c("ExG","NGRDI","NGRDI3","GLI","VARI","RGBVI","MGRVI","TGI","CIVE") %in% cat$index))
  x <- data.frame(R=.2,G=.6,B=.1)
  z <- pheno_rgb_indices(x,c("r","g","b","ExG","NGRDI","NGRDI3","GLI","VARI"))
  expect_equal(z$r+z$g+z$b,1,tolerance=1e-12)
  expect_equal(z$NGRDI,(.6-.2)/(.6+.2),tolerance=1e-12)
  expect_equal(z$NGRDI3,(.6-.2)/(.6+.2+.1),tolerance=1e-12)
  expect_equal(z$GLI,(2*.6-.2-.1)/(2*.6+.2+.1),tolerance=1e-12)
  expect_equal(z$VARI,(.6-.2)/(.6+.2-.1),tolerance=1e-12)
})

test_that("scale-invariant indices agree on 0-1 and 0-255 encodings", {
  a <- pheno_rgb_indices(data.frame(R=.2,G=.6,B=.1),c("ExG","NGRDI","GLI","VARI","RGBVI"))
  b <- pheno_rgb_indices(data.frame(R=51,G=153,B=25.5),c("ExG","NGRDI","GLI","VARI","RGBVI"),scale="byte")
  expect_equal(a,b,tolerance=1e-12,ignore_attr=TRUE)
})

test_that("RGB arrays preserve spatial dimensions", {
  a <- pheno_rgb_indices(pheno_data("leaf_rgb"),c("ExG","GLI","TGI"))
  expect_equal(dim(a),c(96,128,3))
  expect_equal(dimnames(a)[[3]],c("ExG","GLI","TGI"))
})
