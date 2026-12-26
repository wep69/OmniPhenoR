knitr::opts_chunk$set(collapse = TRUE, comment = "#>")
library(OmniPhenoR)

exp <- pheno_experiment(
  "bean_disease_2026",
  "Bean disease progress imaging",
  metadata = list(
    description = "Field experiment with repeated lesion segmentation",
    start_date = "2026-05-10"
  )
)

exp <- pheno_register(exp, "location",
  pheno_location("L1", "Field A", environment = "field"))
exp <- pheno_register(exp, "germplasm",
  pheno_germplasm("G1", "Line 1", "Phaseolus vulgaris"))
exp <- pheno_register(exp, "variable",
  pheno_variable("sev", "disease severity",
                 "lesion area / leaf area", "proportion", "1"))

check <- pheno_miappe_validate(exp)
check$summary
pheno_metadata_missing(exp)

miappe_object <- pheno_miappe_export(exp, format = "list")
round_trip <- pheno_miappe_import(miappe_object)
round_trip$study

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
