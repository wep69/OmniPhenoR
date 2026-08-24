knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)

d <- pheno_data("disease_series")
head(d)

p <- pheno_disease_progress(
  d,
  time = "day",
  severity = "severity",
  group = "plant_id"
)
p

p2 <- pheno_disease_progress(
  d,
  "day",
  "severity",
  group = c("genotype", "plant_id"),
  onset_threshold = 10
)
p2

d1 <- subset(d, plant_id == "D01")
pheno_auc(d1, "day", "severity")
pheno_auc(d1, "day", "severity", standardized = TRUE)

pheno_auc(
  d1,
  "day",
  "severity",
  from = 7,
  to = 21
)

pheno_disease_progress(
  d,
  "day",
  "severity",
  group = "plant_id",
  onset_threshold = 5
)

sm <- pheno_smooth(d1, "day", "severity", method = "spline")
rate <- pheno_derivative(d1, "day", "severity", smooth = "spline")
sm
rate

pheno_changepoints(
  d1,
  "day",
  "severity",
  method = "slope",
  min_segment = 2
)

