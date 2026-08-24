## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)
library(OmniPhenoR)

## ----function-classifier------------------------------------------------------
img <- pheno_data("leaf_rgb")

mock_classifier <- function(z) {
  c(healthy=.20, diseased=.80)
}

pred <- pheno_classify_dl(
  img,
  model=mock_classifier,
  classes=c("healthy", "diseased")
)
pred
pred$prediction
pred$probability
pred$uncertainty

## ----named-probabilities------------------------------------------------------
pred_named <- pheno_classify_dl(
  img,
  model=function(z) c(control=.65, water_stress=.35),
  qc=FALSE
)
pred_named$classes
pred_named$probability

## ----cnn, eval=FALSE----------------------------------------------------------
# net <- pheno_cnn(
#   in_channels=3,
#   classes=3,
#   base_channels=8,
#   dropout=.2
# )
# 
# p_torch <- pheno_classify_dl(
#   img,
#   net,
#   classes=c("healthy", "chlorotic", "necrotic"),
#   device="cpu"
# )

## ----classification-dataset---------------------------------------------------
images <- replicate(12, img, simplify=FALSE)
labels <- rep(c("healthy", "diseased"), 6)
plants <- rep(paste0("plant_", 1:6), each=2)

ds <- pheno_dl_dataset(
  images,
  targets=labels,
  groups=plants,
  task="classification",
  metadata=data.frame(
    block=rep(1:3, each=4),
    date=rep(c("D1", "D2"), 6)
  )
)
ds

## ----classification-split-----------------------------------------------------
sp <- pheno_dl_split(
  ds,
  proportions=c(train=.5, validation=.25, test=.25),
  seed=101
)
sp

## ----classification-training, eval=FALSE--------------------------------------
# fit <- pheno_train(
#   ds,
#   split=sp,
#   architecture="cnn_small",
#   classes=c("healthy", "diseased"),
#   epochs=30,
#   base_channels=8,
#   dropout=.2,
#   learning_rate=1e-3,
#   augmentation=list(
#     operations=c("flip_h", "flip_v"),
#     probability=.5
#   ),
#   seed=101,
#   device="auto",
#   model_id="bean_disease_classifier_v1"
# )
# fit$history

## ----calibration-binary-------------------------------------------------------
truth <- c(0, 1, 1, 0, 1, 0, 1, 0)
p_disease <- c(.05, .90, .72, .15, .61, .35, .95, .08)
cal <- pheno_probability_calibration(truth, p_disease, bins=4)
cal$metrics
cal$calibration

## ----calibration-multiclass---------------------------------------------------
prob <- rbind(
  c(.80,.15,.05),
  c(.20,.70,.10),
  c(.10,.25,.65),
  c(.60,.25,.15),
  c(.25,.60,.15),
  c(.05,.20,.75)
)
truth3 <- c("healthy", "chlorotic", "necrotic", "healthy", "chlorotic", "necrotic")
pheno_probability_calibration(
  truth3,
  prob,
  classes=c("healthy", "chlorotic", "necrotic"),
  bins=3
)$metrics

## ----uncertainty--------------------------------------------------------------
c(
  very_confident=pheno_uncertainty(c(.99,.01), "entropy"),
  intermediate=pheno_uncertainty(c(.75,.25), "entropy"),
  ambiguous=pheno_uncertainty(c(.50,.50), "entropy")
)

## ----uncertainty-methods------------------------------------------------------
c(
  entropy=pheno_uncertainty(c(.55,.45), "entropy"),
  margin=pheno_uncertainty(c(.55,.45), "margin"),
  confidence=pheno_uncertainty(c(.55,.45), "confidence")
)

## ----operational-threshold----------------------------------------------------
p <- pred$probability["diseased"]
decision <- if (p >= .8) "automatic flag" else if (p >= .5) "manual review" else "no flag"
decision

## ----registry-----------------------------------------------------------------
pheno_model_register(
  "classifier_teaching_v1",
  task="classification",
  architecture="cnn_small",
  classes=c("healthy", "diseased"),
  input_size=c(256,256),
  engine="torch",
  seed=101,
  loss="cross_entropy",
  optimizer="Adam",
  provenance=list(split_by="plant_id", purpose="teaching"),
  overwrite=TRUE
)
pheno_model_info("classifier_teaching_v1")

## ----augmentation-guard-------------------------------------------------------
try(
  pheno_dl_augment(img, operations="gamma", probability=1),
  silent=TRUE
)

