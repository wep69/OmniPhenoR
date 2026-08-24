knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)

d <- pheno_data("growth_series")
s <- pheno_series(d,"plant_id","day","trait","value")
pheno_series_validate(s)

q <- pheno_series_qc(s)
table(q$quality_flag)

p1 <- subset(d, plant_id == "P01" & trait == "leaf_area")
pheno_time_outliers(
  p1,
  "day",
  "value",
  method = "local_mad"
)

lo <- pheno_smooth(p1,"day","value",method="loess")
sp <- pheno_smooth(p1,"day","value",method="spline")
ma <- pheno_smooth(p1,"day","value",method="moving_average",window=3)

leaf <- subset(d, trait == "leaf_area")
sens_auc <- pheno_sampling_sensitivity(
  leaf,
  time = "day",
  value = "value",
  subject = "plant_id",
  every = c(2,3),
  metric = "auc"
)
sens_auc

pheno_sampling_sensitivity(
  leaf,"day","value","plant_id",
  every = c(2,3),
  metric = "max_slope"
)

stat <- function(z) {
  avg <- aggregate(value ~ day, z, mean)
  c(mean_auc = pheno_auc(avg,"day","value"),
    maximum = max(avg$value))
}

boot <- pheno_time_bootstrap(
  leaf,
  subject = "plant_id",
  statistic = stat,
  R = 50,
  seed = 123
)
boot$interval

pheno_changepoints(p1,"day","value",method="slope",min_segment=2)

f <- pheno_functional(leaf,"plant_id","day","value")
fp <- pheno_fpca(f,2)
fp$explained

a <- pheno_repeated(leaf,"value","day","treatment","plant_id",engine="lm")
pheno_model_diagnostics(a)

