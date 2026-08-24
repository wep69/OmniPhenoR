knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)

w <- pheno_data("weather_series")
head(w)

p <- subset(pheno_data("growth_series"), trait == "leaf_area")
j <- pheno_weather_join(
  p,
  w,
  pheno_time = "day",
  weather_time = "day",
  by = "environment",
  method = "exact"
)
head(j)

j2 <- pheno_weather_join(
  p,
  w,
  "day",
  "day",
  by = "environment",
  method = "nearest",
  tolerance = 1
)

w7 <- pheno_environment_window(
  w,
  time = "day",
  variables = c("tmean", "rain", "vpd", "soil_moisture"),
  window = 7,
  by = "environment",
  functions = c("mean", "sum", "max", "min")
)
head(w7)

tt <- pheno_thermal_time(
  w,
  "tmin",
  "tmax",
  base = 10,
  by = "environment"
)
head(tt)

d <- pheno_data("growth_series")
pheno_time_cor(
  d,
  id = "plant_id",
  time = "day",
  trait = "trait",
  value = "value",
  trait_x = "leaf_area",
  trait_y = "green_fraction",
  within = TRUE
)

pheno_time_cor(
  d,
  "plant_id",
  "day",
  "trait",
  "value",
  "leaf_area",
  "green_fraction",
  lag = 7,
  within = TRUE
)

