knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)

d <- pheno_data("growth_series")
s <- pheno_series(
  d,
  id = "plant_id",
  time = "day",
  trait = "trait",
  value = "value",
  group = c("treatment", "block", "environment")
)
s

s_date <- pheno_series(
  d,
  id = "plant_id",
  time = "date",
  trait = "trait",
  value = "value",
  group = c("treatment", "block")
)
s_date

validation <- pheno_series_validate(s)
validation
stopifnot(all(validation$pass))

qc <- pheno_series_qc(s)
table(qc$quality_flag)

s2 <- pheno_set_time_origin(
  s,
  origin = 14,
  new_time = "days_after_treatment"
)
head(s2[c("plant_id", "day", "days_after_treatment")])

small <- s[s$plant_id %in% c("P01", "P02") & s$trait == "leaf_area", ]
aligned <- pheno_time_align(
  small,
  grid = seq(0, 28, by = 2),
  method = "linear"
)
aligned

nearest <- pheno_time_align(
  small,
  grid = c(0, 5, 12, 19, 26),
  method = "nearest"
)
nearest

leaf <- subset(d, trait == "leaf_area")
pheno_plot_series(
  leaf,
  time = "day",
  value = "value",
  subject = "plant_id",
  group = "treatment",
  show_individual = TRUE,
  summary = TRUE
)

p1 <- subset(leaf, plant_id == "P01")
lo <- pheno_smooth(p1, "day", "value", method = "loess")
sp <- pheno_smooth(p1, "day", "value", method = "spline")
head(lo)
head(sp)

traits <- pheno_tidy(
  d,
  subject = "plant_id",
  time = "day",
  value = "value",
  trait = "trait"
)
traits

d <- pheno_data("growth_series")
s <- pheno_series(d, "plant_id", "day", "trait", "value",
                  group = c("treatment", "block", "environment"))
stopifnot(all(pheno_series_validate(s)$pass))

leaf <- s[s$trait == "leaf_area", ]
growth <- pheno_growth(
  leaf,
  time = "day",
  value = "value",
  model = "spline",
  group = "plant_id"
)

dynamic <- pheno_growth_traits(growth)
dynamic

