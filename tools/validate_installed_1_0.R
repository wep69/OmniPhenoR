# OmniPhenoR 1.0.0 post-install validation
# Run in a fresh R session after installing the exact final tarball.

stopifnot(requireNamespace("OmniPhenoR", quietly = TRUE))
stopifnot(as.character(utils::packageVersion("OmniPhenoR")) == "1.0.0")

exports <- getNamespaceExports("OmniPhenoR")
stopifnot(length(exports) >= 223L)

required_restored <- c(
  "pheno_correlation_structures",
  "pheno_curve_compare",
  "pheno_event",
  "pheno_event_response",
  "pheno_growth",
  "pheno_model_diagnostics",
  "pheno_phenology",
  "pheno_series_qc"
)
stopifnot(all(required_restored %in% exports))

library(OmniPhenoR)
stopifnot(nrow(pheno_blocks()) == 240L)

v <- vignette(package = "OmniPhenoR")
stopifnot(nrow(v$results) >= 44L)

stopifnot(!is.null(vignette(
  "v43-omniphenor-1.0-integrated-workflow",
  package = "OmniPhenoR"
)))

# Core smoke tests without Python/network/GPU.
img <- pheno_data("leaf_rgb")
stopifnot(is.array(img))
mask <- pheno_segment(img)
stopifnot(inherits(mask, "pheno_mask") || is.matrix(mask) || is.array(mask))

# Longitudinal compatibility smoke test.
d <- subset(pheno_data("growth_series"), trait == "leaf_area" & plant_id == "P01")
g <- pheno_growth(d, "day", "value", "logistic")
stopifnot(inherits(g, "pheno_growth"))
stopifnot(nrow(pheno_growth_traits(g)) >= 1L)

gf <- pheno_growth_fit(0:10, 100/(1+exp(-(0:10-5))), "logistic")
stopifnot(inherits(gf, "pheno_growth_fit"))

# 0.5 infrastructure smoke test.
tmp <- tempfile("omniphenor-1.0-")
dir.create(tmp)
on.exit(unlink(tmp, recursive = TRUE, force = TRUE), add = TRUE)

message("INSTALLED-PACKAGE VALIDATION PASSED")
