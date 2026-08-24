pheno_python_status()
pheno_python_packages(c("plantcv", "ultralytics"), initialize = FALSE)

pheno_python_status(initialize = TRUE)

pheno_python_require("plantcv", action = "check")
pheno_python_require("yolo", action = "check")

pheno_python_require("plantcv", action = "declare")

pheno_backend_registry()
pheno_backend_info("plantcv")
pheno_backend_info("ultralytics_yolo")

adapter <- pheno_python_model(
  predict = function(x) {
    data.frame(
      class = "leaf",
      confidence = 0.94,
      xmin = 20,
      ymin = 15,
      xmax = 105,
      ymax = 90
    )
  },
  task = "object_detection",
  metadata = list(source = "teaching adapter")
)

pred <- pheno_detect(pheno_data("leaf_rgb"), adapter)
pred

env <- pheno_environment_report()
names(env)

f <- tempfile(fileext = ".md")
pheno_environment_report(f)
readLines(f, n = 8)
unlink(f)

pheno_backend_registry("detection|segmentation")
pheno_python_require("plantcv", action = "check")

# Only when the backend is intentionally used:
# pheno_python_status(initialize = TRUE)
# pheno_backend_validate("plantcv", initialize_python = TRUE)
