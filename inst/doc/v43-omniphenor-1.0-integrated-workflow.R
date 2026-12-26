knitr::opts_chunk$set(collapse=TRUE, comment="#>")
library(OmniPhenoR)

img <- pheno_data("leaf_rgb")
idx <- pheno_rgb_indices(img, c("ExG", "GLI", "NGRDI"))
mask <- pheno_segment(img)
morph <- pheno_morphology(mask)
morph

# ds <- pheno_dl_dataset(
#   images = image_files,
#   labels = mask_files,
#   groups = plant_id
# )
# 
# split <- pheno_dl_split(ds, seed = 404)
# 
# model <- pheno_unet(in_channels = 3, out_channels = 2)
# 
# fit <- pheno_train(
#   model,
#   split,
#   seed = 404,
#   device = "auto"
# )

# det <- pheno_detect(
#   image,
#   engine = "yolo",
#   model = registered_model
# )
# 
# instances <- pheno_segment_instances(
#   image,
#   engine = "yolo"
# )
# 
# traits <- pheno_aggregate_traits(
#   instances,
#   by = "plant_id"
# )

growth <- subset(
  pheno_data("growth_series"),
  trait == "leaf_area" & plant_id %in% c("P01", "P02")
)

series <- pheno_series(
  growth,
  id = "plant_id",
  time = "day",
  trait = "trait",
  value = "value"
)

pheno_series_validate(series)

gfit <- pheno_growth(
  growth,
  time = "day",
  value = "value",
  model = "logistic",
  group = "plant_id"
)

pheno_growth_traits(gfit)

# exp <- pheno_experiment(
#   experiment_id = "soybean_drought_2026",
#   title = "Soybean drought and recovery phenotyping"
# )
# 
# exp <- pheno_register(
#   exp,
#   pheno_variable(
#     variable_id = "green_fraction",
#     trait = "canopy greenness",
#     method = "RGB segmentation",
#     scale = "proportion",
#     unit = "1"
#   )
# )
# 
# manifest <- pheno_manifest(exp)
# fair <- pheno_fair_audit(exp)
# fair

d <- subset(pheno_data("drought_recovery"), plant_id %in% unique(plant_id)[1:4])

drought_recovery_long <- function(d) {
  out <- data.frame(
    plant_id = rep(d$plant_id, times = 2),
    treatment = rep(d$treatment, times = 2),
    day = rep(d$day, times = 2),
    trait = rep(c("canopy_cover", "green_fraction"), each = nrow(d)),
    value = c(d$canopy_cover, d$green_fraction)
  )
  out
}
d <- drought_recovery_long(d)

s <- pheno_series(
  d,
  id = "plant_id",
  time = "day",
  trait = "trait",
  value = "value",
  group = "treatment"
)

pheno_series_validate(s)

events <- pheno_event(
  c("stress_start", "rewatering"),
  c(14, 24),
  type = c("stress", "recovery")
)

events

cover <- subset(d, trait == "canopy_cover")

response <- pheno_stress_response(
  cover,
  time = "day",
  value = "value",
  stress_start = 14,
  recovery_start = 24,
  group = "plant_id"
)

response

weather <- pheno_data("weather_series")

window <- pheno_environment_window(
  weather,
  time = "day",
  variables = c("tmean", "rain"),
  window = 7
)

head(window)

# exp <- pheno_experiment(
#   experiment_id = "drought_recovery_demo",
#   title = "Drought and recovery imaging experiment"
# )
# 
# pheno_checksum("phenotypes.parquet")
# 
# pheno_miappe_validate(exp)
# pheno_publish_check(exp)

# remotes::install_github(
#   "wep69/OmniPhenoR",
#   build_vignettes = FALSE
# )
# 
# vignette(package = "OmniPhenoR")
