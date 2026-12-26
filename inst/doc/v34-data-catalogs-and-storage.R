knitr::opts_chunk$set(collapse = TRUE, comment = "#>")
library(OmniPhenoR)

catalog_root <- file.path(tempdir(), "OmniPhenoR_catalog")
catalog <- pheno_catalog(catalog_root)

exp1 <- pheno_experiment(
  "maize_n_2026", "Maize nitrogen experiment",
  root = file.path(tempdir(), "maize_n_2026")
)
pheno_catalog_add(catalog, exp1)
pheno_catalog_find(catalog, study = "maize")
pheno_catalog_summary(catalog)

# Relocation changes only the root; relative registered paths remain stable.
exp2 <- pheno_relocate(exp1, file.path(tempdir(), "archive", "maize_n_2026"))
exp2$root

pheno_storage("memory")
pheno_storage("parquet", root = exp2$root)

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
