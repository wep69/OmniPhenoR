knitr::opts_chunk$set(collapse = TRUE, comment = "#>")
library(OmniPhenoR)

cover <- pheno_variable(
  variable_id = "cc_exg",
  trait = "green canopy cover",
  method = "ExG + Otsu segmentation",
  scale = "proportion",
  unit = "1",
  ontology = "Crop Ontology",
  accession = "example_accession"
)

height <- pheno_variable(
  "height_cm", "plant height", "field ruler",
  "continuous", "cm"
)

pheno_unit_validate(c("1", "cm", "cm2", "degree-day", "unknown"))

exp <- pheno_experiment("semantic_demo")
exp <- pheno_register(exp, "variable", cover)
exp <- pheno_register(exp, "variable", height)
exp <- pheno_register(exp, "sensor",
  pheno_sensor("RGB1", "RGB camera", model = "Example camera"))
exp <- pheno_register(exp, "protocol",
  pheno_protocol("SEG1", "Canopy segmentation", version = "1.0"))
exp$variables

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
