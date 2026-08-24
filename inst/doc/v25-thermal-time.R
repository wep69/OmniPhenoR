knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)

w <- pheno_data("weather_series")
head(w)

tt1 <- pheno_thermal_time(
  w,
  tmin = "tmin",
  tmax = "tmax",
  base = 10,
  method = "mean_clamp",
  by = "environment"
)
head(tt1)

tt2 <- pheno_thermal_time(
  w,
  "tmin",
  "tmax",
  base = 10,
  method = "minmax_clamp",
  by = "environment"
)

tt3 <- pheno_thermal_time(
  w,
  "tmin",
  "tmax",
  base = 10,
  upper = 30,
  method = "minmax_clamp",
  by = "environment"
)

leaf <- subset(pheno_data("growth_series"), trait == "leaf_area")
leaf_tt <- pheno_weather_join(
  leaf,
  tt1,
  pheno_time = "day",
  weather_time = "day",
  by = "environment"
)
head(leaf_tt[c("plant_id", "day", "thermal_time", "value")])

g_calendar <- pheno_growth(
  subset(leaf, plant_id == "P01"), "day", "value", "spline"
)

g_thermal <- pheno_growth(
  subset(leaf_tt, plant_id == "P01"), "thermal_time", "value", "spline"
)

s <- pheno_series(leaf, "plant_id", "day", "trait", "value")
s <- pheno_set_time_origin(s, 7, "days_after_treatment")
head(s[c("day", "days_after_treatment")])

win <- pheno_environment_window(
  w,
  time = "day",
  variables = c("rain", "vpd", "soil_moisture"),
  window = 7,
  by = "environment",
  functions = c("mean", "sum", "max")
)
head(win)

