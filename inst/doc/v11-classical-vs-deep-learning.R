## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)
library(OmniPhenoR)

## ----data---------------------------------------------------------------------
img <- pheno_data("leaf_rgb")
truth <- pheno_data("leaf_mask")

## ----classical----------------------------------------------------------------
classical <- pheno_segment(
  img,
  index="ExG",
  threshold="otsu",
  min_size=50
)
pheno_segmentation_metrics(truth, classical)

## ----model--------------------------------------------------------------------
probability_model <- function(z) {
  exg <- pheno_rgb_indices(z,"ExG")[,,1]
  plogis(30*(exg-median(exg)))
}
model_pred <- pheno_segment_dl(
  img,
  probability_model,
  classes=c("background","leaf"),
  qc=FALSE
)
pheno_segmentation_metrics(truth, model_pred)

## ----comparison---------------------------------------------------------------
pheno_compare_segmentation(
  truth,
  ExG_Otsu=classical,
  probability_model=model_pred
)

## ----cover-bias---------------------------------------------------------------
pheno_compare_segmentation(
  truth,
  ExG_Otsu=classical,
  probability_model=model_pred,
  phenotype_fun=mean
)

## ----morphometry--------------------------------------------------------------
truth_shape <- pheno_morphology(truth)
classic_shape <- pheno_morphology(classical)
model_shape <- pheno_morphology(model_pred$mask)

rbind(
  truth=truth_shape[,c("area_px","perimeter_px","circularity")],
  classical=classic_shape[,c("area_px","perimeter_px","circularity")],
  model=model_shape[,c("area_px","perimeter_px","circularity")]
)

## ----benchmark----------------------------------------------------------------
bm <- pheno_benchmark(
  img,
  methods=list(
    classical=function(z) pheno_segment(z,"ExG"),
    probability=function(z) pheno_segment_dl(z,probability_model,
      classes=c("background","leaf"),qc=FALSE)
  ),
  repetitions=2,
  device="cpu"
)
bm

## ----torch-comparison, eval=FALSE---------------------------------------------
# net <- pheno_unet(3,2,base_channels=8)
# # Train on independent grouped data before evaluating.
# torch_pred <- pheno_segment_dl(
#   img,
#   net,
#   classes=c("background","leaf"),
#   device="auto"
# )
# pheno_compare_segmentation(
#   truth,
#   ExG_Otsu=classical,
#   trained_U_Net=torch_pred,
#   phenotype_fun=mean
# )

## ----tile-benchmark-----------------------------------------------------------
small <- pheno_data("leaf_rgb")
pheno_benchmark(
  small,
  list(
    exg=function(z) pheno_rgb_indices(z,"ExG"),
    mask=function(z) pheno_segment(z,"ExG")
  ),
  repetitions=1
)

## ----uncertainty--------------------------------------------------------------
c(
  model_entropy_mean=mean(model_pred$uncertainty),
  threshold=model_pred$threshold
)

