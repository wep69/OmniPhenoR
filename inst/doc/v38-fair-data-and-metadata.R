knitr::opts_chunk$set(collapse = TRUE, comment = "#>")
library(OmniPhenoR)

exp <- pheno_experiment(
  "cotton_rgb_2026",
  "Cotton RGB phenotyping dataset",
  metadata = list(
    description = "Repeated RGB canopy phenotyping",
    doi = "10.0000/example-doi",
    repository = "example repository"
  )
)
exp$licenses <- pheno_license(
  "ccby4", "CC BY 4.0",
  "https://creativecommons.org/licenses/by/4.0/",
  applies_to = "data"
)
exp$access <- pheno_access_policy("open")

fair <- pheno_fair_audit(exp)
fair
subset(fair, status == "incomplete")

# Optional machine-readable discovery metadata:
# pheno_to_jsonld(exp)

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
