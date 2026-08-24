args <- commandArgs(trailingOnly = TRUE)
lib <- if (length(args)) normalizePath(args[1], winslash = "/", mustWork = TRUE) else .libPaths()[1]

if (!requireNamespace("OmniPhenoR", quietly = TRUE, lib.loc = lib)) stop("OmniPhenoR is not installed in the selected library")

v <- vignette(package = "OmniPhenoR", lib.loc = lib)
info <- v$results
if (is.null(info) || nrow(info) < 1L) stop("No installed vignettes were registered")

pkg_doc <- system.file("doc", package = "OmniPhenoR", lib.loc = lib)
if (!nzchar(pkg_doc) || !dir.exists(pkg_doc)) stop("Installed doc directory was not found")
html <- setdiff(list.files(pkg_doc, pattern = "[.]html$", full.names = FALSE), "index.html")

expected <- 23L
if (nrow(info) < expected) stop(sprintf("Expected at least %d registered vignettes, found %d", expected, nrow(info)))
if (length(html) < expected) stop(sprintf("Expected at least %d installed HTML files, found %d", expected, length(html)))

for (id in c("v00-foundations-to-advanced-tutorial", "v17-yolo-workflows", "v22-python-environments-and-reproducibility")) {
  z <- vignette(id, package = "OmniPhenoR", lib.loc = lib)
  if (is.null(z)) stop("Could not resolve installed vignette: ", id)
}

cat(sprintf("INSTALLED_VIGNETTES_OK: %d registered entries, %d HTML outputs\n", nrow(info), length(html)))
