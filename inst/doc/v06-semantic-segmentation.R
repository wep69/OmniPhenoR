## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)
library(OmniPhenoR)

## ----data---------------------------------------------------------------------
img <- pheno_data("leaf_rgb")
truth <- pheno_data("leaf_mask")

c(height=nrow(truth), width=ncol(truth), truth_fraction=mean(truth))

## ----native-------------------------------------------------------------------
native <- pheno_segment(
  img,
  index="ExG",
  threshold="otsu",
  min_size=50,
  engine="native"
)

native
pheno_segmentation_metrics(truth, native)

## ----auto-native--------------------------------------------------------------
auto_native <- pheno_segment(img, index="ExG", engine="auto")
attr(auto_native, "engine_reason")

## ----auto-model---------------------------------------------------------------
mock_prob <- function(z) {
  exg <- pheno_rgb_indices(z, "ExG")[, , 1]
  plogis(25 * (exg - median(exg)))
}

model_pred <- pheno_segment(
  img,
  engine="auto",
  model=mock_prob,
  return="prediction",
  classes=c("background", "leaf")
)
model_pred$provenance$engine_reason

## ----probabilities------------------------------------------------------------
dim(model_pred$probability)
range(model_pred$probability[, , "leaf"])
summary(as.vector(model_pred$uncertainty))

## ----thresholds---------------------------------------------------------------
p_leaf <- model_pred$probability[, , "leaf"]
thresholds <- c(.30, .50, .70)
threshold_results <- lapply(thresholds, function(t) {
  m <- p_leaf >= t
  z <- pheno_segmentation_metrics(truth, m)
  data.frame(threshold=t, z)
})
do.call(rbind, threshold_results)

## ----unet, eval=FALSE---------------------------------------------------------
# net <- pheno_unet(
#   in_channels=3,
#   out_channels=2,
#   base_channels=8,
#   dropout=.1
# )
# 
# pred_torch <- pheno_segment_dl(
#   img,
#   net,
#   classes=c("background", "leaf"),
#   device="cpu"
# )

## ----metrics-perfect----------------------------------------------------------
pheno_segmentation_metrics(truth, truth)

## ----compare------------------------------------------------------------------
perfect_probability <- function(z) matrix(as.numeric(truth), nrow(truth), ncol(truth))
perfect_pred <- pheno_segment_dl(
  img,
  perfect_probability,
  classes=c("background", "leaf"),
  qc=FALSE
)

comparison <- pheno_compare_segmentation(
  truth,
  classical=native,
  probability_model=perfect_pred
)
comparison

## ----phenotype-bias-----------------------------------------------------------
pheno_compare_segmentation(
  truth,
  classical=native,
  probability_model=perfect_pred,
  phenotype_fun=mean
)

## ----morphology---------------------------------------------------------------
shape <- pheno_morphology(perfect_pred$mask)
shape[, c("area_px", "perimeter_px", "circularity", "aspect_ratio")]

## ----multiclass---------------------------------------------------------------
lesion <- pheno_data("lesion_mask")
multiclass_fun <- function(z) {
  pr <- array(0.02, c(nrow(truth), ncol(truth), 3),
              dimnames=list(NULL,NULL,c("background","healthy_leaf","lesion")))
  pr[, , "background"] <- ifelse(!truth, .96, .02)
  pr[, , "healthy_leaf"] <- ifelse(truth & !lesion, .96, .02)
  pr[, , "lesion"] <- ifelse(lesion, .96, .02)
  den <- apply(pr, c(1,2), sum)
  for (k in 1:3) pr[, , k] <- pr[, , k] / den
  pr
}

multi <- pheno_segment_dl(
  img,
  multiclass_fun,
  classes=c("background", "healthy_leaf", "lesion"),
  qc=FALSE
)
table(multi$mask)
attr(multi$mask, "class_labels")

## ----postprocessing-----------------------------------------------------------
all_green <- function(z) matrix(.8, dim(z)[1], dim(z)[2])
post <- pheno_segment(
  img,
  engine="torch",
  model=all_green,
  threshold=.5,
  min_size=50,
  return="prediction",
  classes=c("background", "leaf")
)
mean(post$mask)

## ----uncertainty--------------------------------------------------------------
confident <- pheno_validation_data("ml")$probability
ambiguous <- pheno_validation_data("ml")$ambiguous_probability

c(
  confident_entropy=mean(pheno_uncertainty(confident, "entropy")),
  ambiguous_entropy=mean(pheno_uncertainty(ambiguous, "entropy"))
)

