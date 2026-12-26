knitr::opts_chunk$set(collapse = TRUE, comment = "#>")
library(OmniPhenoR)

exp <- pheno_experiment(
  "release_candidate",
  "Reusable phenotyping dataset",
  metadata = list(
    description = "Example release candidate",
    repository = "institutional repository"
  )
)
exp$licenses <- pheno_license(
  "ccby4", "CC BY 4.0",
  "https://creativecommons.org/licenses/by/4.0/",
  applies_to = "data"
)
exp$access <- pheno_access_policy("open")

pheno_privacy_audit(exp)
pheno_miappe_validate(exp)$summary
pheno_fair_audit(exp)
pheno_publish_check(exp)

# A publication check is diagnostic. Missing MIAPPE fields should be completed
# from the real experiment; they must never be invented automatically.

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
