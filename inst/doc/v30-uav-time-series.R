knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)

d <- subset(pheno_data("growth_series"), trait == "leaf_area")
# teaching substitute: treat plant_id as plot_id
s <- pheno_series(
  d,
  id = "plant_id",
  time = "day",
  trait = "trait",
  value = "value",
  group = c("block", "treatment")
)
s

pheno_series_validate(s)

pheno_time_align(
  s,
  grid = seq(0,28,by=7),
  method = "exact"
)

w <- pheno_data("weather_series")
joined <- pheno_weather_join(
  d,
  w,
  pheno_time = "day",
  weather_time = "day",
  by = "environment"
)
head(joined)

pheno_tidy(
  d,
  subject = "plant_id",
  time = "day",
  value = "value"
)

f <- pheno_functional(d,"plant_id","day","value")
fp <- pheno_fpca(f,2)
head(fp$scores)

m <- pheno_repeated(
  d,
  response = "value",
  time = "day",
  treatment = "treatment",
  subject = "plant_id",
  block = "block",
  engine = "lm"
)
m

