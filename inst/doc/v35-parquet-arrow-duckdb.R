knitr::opts_chunk$set(collapse = TRUE, comment = "#>")
library(OmniPhenoR)

traits <- data.frame(
  plot_id = rep(paste0("P", 1:4), each = 3),
  day = rep(c(0, 7, 14), 4),
  canopy_cover = seq(.08, .88, length.out = 12)
)

# Core formats require no database engine.
rds_path <- tempfile(fileext = ".rds")
pheno_table_write(traits, rds_path, backend = "rds")
pheno_table_read(rds_path, backend = "rds")

# In-memory query uses the same semantic filter idea.
pheno_query(traits, plot_id = "P2")

# Optional larger-than-memory workflows:
# parquet_path <- tempfile(fileext = ".parquet")
# pheno_table_write(traits, parquet_path, backend = "parquet")
# ds <- pheno_dataset(parquet_path, backend = "parquet")
# con <- pheno_db(":memory:")
# pheno_db_register(con, "traits", traits)
# pheno_db_query(con, "SELECT plot_id, AVG(canopy_cover) AS mean_cc FROM traits GROUP BY plot_id")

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
