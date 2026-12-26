knitr::opts_chunk$set(collapse = TRUE, comment = "#>")
library(OmniPhenoR)

exp <- pheno_experiment(
  "maize_growth",
  "Maize longitudinal growth",
  tables = list(
    traits = data.frame(
      plot_id = c("P1", "P2"),
      max_leaf_area = c(120, 133)
    )
  )
)

before <- pheno_snapshot(exp, "before_export")

bundle <- file.path(tempdir(), "maize_growth_bundle")
pheno_pack(exp, bundle, profile = "analysis", overwrite = TRUE)
restored <- pheno_pack_open(bundle)
restored$study

pheno_dataset_readme(restored)
pheno_citation(restored)

after <- pheno_snapshot(restored, "after_export")
pheno_diff(before, after)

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
