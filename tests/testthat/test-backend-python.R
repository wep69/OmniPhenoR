test_that("Python inspection is non-initializing by default", {
  z <- pheno_python_status(FALSE, packages = c("plantcv","ultralytics"))
  expect_true(all(c("capability","available","version","initialized") %in% names(z)))
  expect_true(any(z$capability == "reticulate"))
  req <- pheno_python_require("plantcv", action="check")
  expect_match(req$packages, "plantcv")
  expect_false(req$action == "declare")
})

test_that("backend registry exposes licensing and status", {
  z <- pheno_backend_registry()
  expect_true(all(c("plantcv","ultralytics_yolo","leafmachine2") %in% z$backend_id))
  expect_match(pheno_backend_info("ultralytics_yolo")$license, "AGPL")
  expect_true(pheno_backend_validate("native")$available)
})
