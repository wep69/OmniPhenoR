knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)

d <- subset(pheno_data("growth_series"), trait == "leaf_area")
with(d, table(treatment, block))
length(unique(d$plant_id))

m_lm <- pheno_repeated(
  d,
  response = "value",
  time = "day",
  treatment = "treatment",
  subject = "plant_id",
  block = "block",
  engine = "lm"
)
m_lm

m_ar1 <- pheno_repeated(
  d,
  "value",
  "day",
  "treatment",
  "plant_id",
  block = "block",
  engine = "nlme",
  correlation = "ar1",
  random_slope = TRUE
)

pheno_correlation_structures()

m_ind <- pheno_repeated(d,"value","day","treatment","plant_id",
                        engine="nlme",correlation="independence",method="ML")
m_car <- pheno_repeated(d,"value","day","treatment","plant_id",
                        engine="nlme",correlation="car1",method="ML")
pheno_repeated_compare(m_ind,m_car)

m_lme4 <- pheno_repeated(
  d,"value","day","treatment","plant_id",
  engine="lme4",
  correlation="independence"
)

ct <- pheno_time_contrasts(
  d,
  response = "value",
  time = "day",
  treatment = "treatment",
  at = c(14, 28),
  method = "observed"
)
ct$means
ct$contrasts

pheno_time_contrasts(
  m_ar1,
  at = c(14, 28),
  method = "emmeans",
  adjust = "tukey"
)

pheno_curve_compare(
  d,
  "value",
  "day",
  "treatment",
  subject = "plant_id"
)

pheno_model_diagnostics(m_lm)

