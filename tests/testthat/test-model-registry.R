test_that("model registry stores provenance and round-trips", {
  pheno_model_register("test_registry", "classification", "cnn_small",
                       classes = c("A","B"), seed = 11, overwrite = TRUE)
  x <- pheno_model_info("test_registry")
  expect_s3_class(x, "pheno_model_record")
  expect_equal(x$classes, c("A","B"))
  tab <- pheno_model_registry("class")
  expect_true("test_registry" %in% tab$model_id)
  f <- tempfile(fileext = ".rds")
  pheno_model_save(x, f)
  y <- pheno_model_load(f, register = FALSE)
  expect_equal(y$model_id, x$model_id)
  unlink(f)
})

test_that("consolidated block registry is complete and preserves the 0.2.0 generation", {
  # WHY: the 1.0.0 consolidation merges all five generations into one registry
  # of 240 blocks; the 40 blocks introduced in 0.2.0 must remain present.
  b <- pheno_blocks()
  expect_equal(nrow(b), 240)
  expect_equal(sum(b$introduced == "0.2.0"), 40)
  expect_true(all(b$status == "implemented"))
})
