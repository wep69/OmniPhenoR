knitr::opts_chunk$set(collapse = TRUE, comment = "#>")
library(OmniPhenoR)

client <- pheno_brapi(
  "https://example.org",
  version = "2.1"
)
pheno_brapi_status(client)
pheno_brapi_capabilities(client)

# No request is sent. This returns a fully inspectable request specification.
req <- pheno_brapi_call(
  client,
  endpoint = "/brapi/v2/studies",
  method = "GET",
  dry_run = TRUE
)
req

exp <- pheno_experiment("S1", "Soybean trial")
payload <- pheno_brapi_export(exp)
payload$study

fixture <- list(study = list(studyDbId = "S2", studyName = "Imported trial"))
pheno_brapi_import(fixture)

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
