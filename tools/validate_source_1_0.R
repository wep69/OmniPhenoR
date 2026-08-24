# OmniPhenoR 1.0.0 source-level validation
# Run from the package root after installing development dependencies.

stopifnot(file.exists("DESCRIPTION"))
desc <- read.dcf("DESCRIPTION")
stopifnot(unname(desc[1, "Package"]) == "OmniPhenoR")
stopifnot(unname(desc[1, "Version"]) == "1.0.0")

required <- c("roxygen2", "testthat", "rmarkdown", "knitr")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  stop("Install required validation packages first: ", paste(missing, collapse = ", "))
}

message("1. Regenerating documentation/NAMESPACE...")
roxygen2::roxygenise(load_code = roxygen2::load_source)

message("2. Verifying 1.0 API union...")
ledger <- read.csv(
  file.path("inst", "metadata", "api_compatibility_1.0.csv"),
  stringsAsFactors = FALSE
)
ns <- readLines("NAMESPACE", warn = FALSE)
ns_exports <- sub("^export\\((.*)\\)$", "\\1", grep("^export\\(", ns, value = TRUE))
stopifnot(all(ledger$function %in% ns_exports))
stopifnot(length(unique(ledger$function)) == 223L)

message("3. Running complete unit/scientific test suite...")
testthat::test_local(stop_on_failure = TRUE)

message("4. Checking implementation registry...")
pkgload_ok <- requireNamespace("pkgload", quietly = TRUE)
if (pkgload_ok) {
  pkgload::load_all(".", quiet = TRUE)
  stopifnot(nrow(pheno_blocks()) == 240L)
}

message("5. Rebuilding every vignette authoritatively...")
# Remove only generated vignette documents, not sources or frozen teaching data.
old_html <- list.files(file.path("inst", "doc"), pattern = "^v[0-9][0-9]-.*[.]html$", full.names = TRUE)
if (length(old_html)) unlink(old_html)

devtools_ok <- requireNamespace("devtools", quietly = TRUE)
if (devtools_ok) {
  devtools::build_vignettes()
} else {
  tools::buildVignettes(dir = ".")
}

rmd <- list.files("vignettes", pattern = "^v[0-9][0-9]-.*[.]Rmd$")
html <- list.files(file.path("inst", "doc"), pattern = "^v[0-9][0-9]-.*[.]html$")
stopifnot(length(rmd) == 44L)
stopifnot(length(html) == 44L)

message("6. Reference ledger integrity...")
refs <- read.csv(
  file.path("inst", "metadata", "reference_verification.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
stopifnot(!anyDuplicated(refs$key))
stopifnot(all(nzchar(refs$source_1)))
stopifnot(all(nzchar(refs$source_2)))

message("7. Confirm no validation scratch files would enter the build...")
scratch <- list.files(".", pattern = "^validation_.*[.](log|out|err|txt)$", recursive = TRUE)
stopifnot(length(scratch) == 0L)

message("SOURCE-LEVEL VALIDATION PASSED")
