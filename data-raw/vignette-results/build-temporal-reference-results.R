# Rebuild compact deterministic reference outputs used by OmniPhenoR 0.4.0
# documentation. This script intentionally uses no network access and no
# optional Python/GPU backend.

out_dir <- file.path("inst", "extdata", "vignette-results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

thermal_input <- data.frame(day = 0:3, tmin = c(8, 10, 12, 14), tmax = c(20, 22, 24, 26))
thermal <- pheno_thermal_time(thermal_input, "tmin", "tmax", base = 10)
utils::write.csv(thermal, file.path(out_dir, "thermal_time_reference.csv"), row.names = FALSE)

curve <- data.frame(day = 0:4, value = c(0, 1, 3, 6, 10))
auc <- data.frame(
  metric = c("auc", "standardized_auc"),
  value = c(pheno_auc(curve, "day", "value"), pheno_auc(curve, "day", "value", standardized = TRUE))
)
utils::write.csv(auc, file.path(out_dir, "temporal_auc_reference.csv"), row.names = FALSE)

stress <- data.frame(
  plant_id = rep(c("A", "B"), each = 8),
  day = rep(0:7, 2),
  value = c(10, 10, 10, 8, 6, 7, 8, 9, 12, 12, 12, 10, 8, 9, 10, 11)
)
stress_out <- pheno_stress_response(stress, "day", "value", stress_start = 3,
                                    recovery_start = 5, group = "plant_id")
utils::write.csv(stress_out, file.path(out_dir, "stress_response_reference.csv"), row.names = FALSE)

sampling <- pheno_sampling_sensitivity(curve, "day", "value", every = c(1, 2), metric = "auc")
utils::write.csv(sampling, file.path(out_dir, "temporal_sampling_reference.csv"), row.names = FALSE)
