knitr::opts_chunk$set(collapse = TRUE, comment = "#>")
library(OmniPhenoR)

design <- data.frame(
  plot_id = paste0("P", 1:6),
  treatment = rep(c("Control", "Drought"), each = 3),
  block = rep(1:3, 2)
)

exp <- pheno_experiment(
  study = "soybean_drought_2026",
  title = "RGB phenotyping of soybean under drought",
  root = tempdir(),
  metadata = list(
    description = "Repeated RGB imaging under controlled water deficit",
    year = 2026,
    crop = "soybean"
  ),
  design = design
)

exp <- pheno_register(
  exp, "variable",
  pheno_variable(
    "cc_exg", "green canopy cover",
    "ExG + Otsu segmentation", "proportion", "1"
  )
)
exp <- pheno_register(
  exp, "germplasm",
  pheno_germplasm("G1", "Cultivar A", "Glycine max")
)
exp

exp2 <- pheno_experiment(
  study = "validation_example",
  title = "Validation example",
  metadata = list(description = "Teaching example")
)

miappe_check <- pheno_miappe_validate(exp2)
miappe_check$summary

fair_check <- pheno_fair_audit(exp2)
subset(fair_check, status == "incomplete")

root <- tempfile("portable_exp_")
dir.create(root)
example_file <- file.path(root, "traits.csv")
write.csv(data.frame(plot = c("P1", "P2"), value = c(0.42, 0.55)),
          example_file, row.names = FALSE)

portable <- pheno_experiment("portable", root = root)
portable <- pheno_file_register(portable, example_file, type = "phenotype_table")
pheno_manifest(portable)
pheno_verify_manifest(portable)

# remotes::install_github(
#   "wep69/OmniPhenoR",
#   build_vignettes = FALSE
# )
