# Run only after the Python-free core package has passed its release checks.
library(OmniPhenoR)

cat("=== NON-INITIALIZING STATUS ===\n")
print(pheno_python_status(initialize = FALSE))

cat("\n=== INITIALIZED PYTHON STATUS ===\n")
print(pheno_python_status(initialize = TRUE))

cat("\n=== BACKEND REGISTRY ===\n")
print(pheno_backend_registry())

for (backend in c("plantcv", "yolo", "opencv")) {
  cat("\n===", backend, "===\n")
  print(pheno_python_validate(backend, initialize = TRUE))
}

report <- tempfile(fileext = ".md")
pheno_environment_report(report, initialize_python = TRUE)
cat("\nEnvironment report:", report, "\n")
cat("NOTE: import availability is not scientific validation. Validate each real backend/model on known truth separately.\n")
