knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)

d <- pheno_data("drought_recovery")
head(d)

events <- pheno_event(
  event = c("irrigation_stop", "rewatering"),
  time = c(14,24),
  type = c("stress", "recovery")
)
events

r <- pheno_event_response(
  d,
  time = "day",
  value = "canopy_cover",
  event_time = 14,
  group = "plant_id",
  pre = 7,
  post = 14
)
r

r2 <- pheno_event_response(
  d,
  "day",
  "green_fraction",
  event_time = 14,
  group = c("treatment", "plant_id")
)
r2

stress <- subset(d, treatment == "stress")
sr <- pheno_stress_response(
  stress,
  time = "day",
  value = "canopy_cover",
  stress_start = 14,
  recovery_start = 24,
  group = "plant_id"
)
sr

cover <- pheno_stress_response(stress,"day","canopy_cover",14,24,"plant_id")
green <- pheno_stress_response(stress,"day","green_fraction",14,24,"plant_id")
cover
green

p <- subset(stress, plant_id == "R06")
pheno_derivative(
  p[p$day >= 24, ],
  "day",
  "canopy_cover",
  smooth = "spline"
)

w <- subset(pheno_data("weather_series"), environment == "E1")
win <- pheno_environment_window(
  w,
  "day",
  c("vpd", "rain", "soil_moisture"),
  window = 5,
  functions = c("mean", "sum", "min")
)
head(win)

