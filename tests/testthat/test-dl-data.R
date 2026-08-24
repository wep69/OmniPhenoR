test_that("group-aware splitting prevents leakage", {
  ds <- pheno_dl_dataset(as.list(1:12), targets = rep(c("A","B"),6),
                         groups = rep(paste0("plant",1:6), each=2), task="classification")
  sp <- pheno_dl_split(ds, seed=4)
  expect_s3_class(sp, "pheno_split")
  expect_length(intersect(sp$groups$train, sp$groups$validation), 0)
  expect_length(intersect(sp$groups$train, sp$groups$test), 0)
  expect_length(intersect(sp$groups$validation, sp$groups$test), 0)
  expect_equal(sort(c(sp$train,sp$validation,sp$test)), 1:12)
})

test_that("augmentation keeps image and mask aligned", {
  img <- pheno_data("leaf_rgb"); m <- pheno_data("leaf_mask")
  a <- pheno_dl_augment(img,m,operations=c("flip_h","rotate90"),probability=1,seed=2)
  expect_equal(dim(a$image)[1:2], dim(a$target))
  expect_true(all(a$target %in% c(TRUE,FALSE)))
  expect_error(pheno_dl_augment(img,operations="brightness",probability=1), "phenotype")
  b <- pheno_dl_augment(img,operations="brightness",probability=1,
                        phenotype_preserving=FALSE,seed=3)
  expect_equal(dim(b$image),dim(img))
})
