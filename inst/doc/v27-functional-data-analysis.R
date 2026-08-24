knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)

d <- subset(pheno_data("growth_series"), trait == "leaf_area")
f <- pheno_functional(
  d,
  id = "plant_id",
  time = "day",
  value = "value"
)
f

f_dense <- pheno_functional(
  d,
  "plant_id",
  "day",
  "value",
  grid = seq(0, 28, by = 2),
  method = "linear"
)
dim(f_dense$matrix)

f_near <- pheno_functional(
  d,
  "plant_id",
  "day",
  "value",
  grid = seq(0, 28, by = 4),
  method = "nearest"
)

fp <- pheno_fpca(f, ncomp = 3)
fp$explained
head(fp$scores)

scores <- as.data.frame(fp$scores)
design <- unique(d[c("plant_id", "treatment", "block")])
score_design <- merge(scores, design, by.x = "id", by.y = "plant_id")
score_design

clusters <- pheno_trajectory_cluster(
  f,
  centers = 3,
  representation = "fpca",
  ncomp = 2,
  seed = 123
)
clusters

all_d <- pheno_data("growth_series")
area_fun <- pheno_functional(subset(all_d, trait=="leaf_area"),
                             "plant_id","day","value")
green_fun <- pheno_functional(subset(all_d, trait=="green_fraction"),
                              "plant_id","day","value")

p1 <- subset(d, plant_id == "P01")
dv <- pheno_derivative(p1, "day", "value", smooth = "spline")
dv

pheno_sampling_sensitivity(
  d,
  time = "day",
  value = "value",
  subject = "plant_id",
  every = c(2,3),
  metric = "auc"
)

