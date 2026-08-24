pheno_vignettes()
pheno_vignettes("Python|YOLO")

pheno_example_result("mock_yolo_leaf_detection")
pheno_example_result("cross_engine_demo")

env <- pheno_environment_report()
env$R
env$OmniPhenoR

pheno_environment_report(
  "environment.md",
  initialize_python = TRUE
)

pheno_pretrained_models()
pheno_model_cache(create=FALSE)

pheno_model_download(
  url = model_url,
  destfile = file.path(pheno_model_cache(create=TRUE), "model.bin"),
  sha256 = expected_hash,
  license = license_notice,
  accept_license = TRUE
)
