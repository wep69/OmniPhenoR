knitr::opts_chunk$set(collapse = TRUE, comment = "#>")
library(OmniPhenoR)

root <- tempfile("phenotyping_exp_")
dir.create(root)
raw <- file.path(root, "image_001.txt")
writeLines("synthetic image placeholder", raw)

exp <- pheno_experiment("trace_demo", root = root)
exp <- pheno_file_register(exp, raw, type = "raw_image")
pheno_manifest(exp)
pheno_verify_manifest(exp)

exp <- pheno_lineage_add(
  exp,
  input_id = exp$files$file_id[1],
  output_id = "mask_001",
  operation = "segmentation",
  details = "native threshold workflow"
)
exp <- pheno_lineage_add(
  exp, "mask_001", "traits_001", "morphology"
)
pheno_lineage(exp)
pheno_reproducibility_bundle(exp)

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
