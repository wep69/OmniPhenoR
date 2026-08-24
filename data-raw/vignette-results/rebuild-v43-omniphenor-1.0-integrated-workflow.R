# OmniPhenoR 1.0.0
# Authoritative rebuild script for the integrated v43 vignette.
#
# This script is developer-facing. It is not executed during package installation.
# Run only after the package source passes unit tests and optional dependencies
# required by deliberately evaluated chunks are installed.

stopifnot(requireNamespace("rmarkdown", quietly = TRUE))
stopifnot(requireNamespace("knitr", quietly = TRUE))

rmarkdown::render(
  "vignettes/v43-omniphenor-1.0-integrated-workflow.Rmd",
  output_format = rmarkdown::html_vignette(),
  output_dir = "inst/doc",
  clean = TRUE,
  envir = new.env(parent = globalenv())
)
