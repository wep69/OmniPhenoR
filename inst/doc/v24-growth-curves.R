knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)

d <- subset(pheno_data("growth_series"),
            plant_id == "P01" & trait == "leaf_area")
d

g_log <- pheno_growth(
  d,
  time = "day",
  value = "value",
  model = "logistic"
)
g_log
pheno_growth_traits(g_log)

g_gom <- pheno_growth(
  d,
  "day",
  "value",
  model = "gompertz"
)
pheno_growth_traits(g_gom)

g_rich <- pheno_growth(
  d,
  "day",
  "value",
  model = "richards"
)
g_rich

g_sp <- pheno_growth(d, "day", "value", model = "spline")
pheno_growth_traits(g_sp, grid_points = 301)

leaf <- subset(pheno_data("growth_series"), trait == "leaf_area")
g_all <- pheno_growth(
  leaf,
  "day",
  "value",
  model = "spline",
  group = "plant_id"
)
traits <- pheno_growth_traits(g_all)
traits

agr <- pheno_agr(d, "day", "value")
agr

rgr <- pheno_rgr(d, "day", "value")
rgr

pheno_auc(d, "day", "value")
pheno_auc(d, "day", "value", standardized = TRUE)
pheno_auc(d, "day", "value", from = 7, to = 21)

d1 <- pheno_derivative(d, "day", "value", smooth = "spline")
d1

summary_by_plant <- pheno_curve_compare(
  leaf,
  response = "value",
  time = "day",
  treatment = "treatment",
  subject = "plant_id"
)
summary_by_plant

pheno_model_diagnostics(g_log)

d <- subset(pheno_data("growth_series"), plant_id == "P01" & trait == "leaf_area")
f_lin <- pheno_growth(d, "day", "value", model = "linear")
f_quad <- pheno_growth(d, "day", "value", model = "quadratic")
f_spl <- pheno_growth(d, "day", "value", model = "spline")
rbind(
  linear = pheno_growth_traits(f_lin)[1, c("auc", "max_growth_rate", "time_max_growth")],
  quadratic = pheno_growth_traits(f_quad)[1, c("auc", "max_growth_rate", "time_max_growth")],
  spline = pheno_growth_traits(f_spl)[1, c("auc", "max_growth_rate", "time_max_growth")]
)

