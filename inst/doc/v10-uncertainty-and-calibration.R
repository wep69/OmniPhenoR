## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)
library(OmniPhenoR)

## ----entropy------------------------------------------------------------------
probs <- list(
  confident=c(.99,.01),
  moderate=c(.75,.25),
  ambiguous=c(.50,.50)
)
sapply(probs, pheno_uncertainty, method="entropy")

## ----margin-------------------------------------------------------------------
sapply(probs, pheno_uncertainty, method="margin")

## ----confidence---------------------------------------------------------------
sapply(probs, pheno_uncertainty, method="confidence")

## ----pixel-uncertainty--------------------------------------------------------
ml <- pheno_validation_data("ml")
u_confident <- pheno_uncertainty(ml$probability, "entropy")
u_ambiguous <- pheno_uncertainty(ml$ambiguous_probability, "entropy")

c(
  mean_confident=mean(u_confident),
  mean_ambiguous=mean(u_ambiguous)
)
attr(u_confident, "summary")

## ----confidently-wrong--------------------------------------------------------
pheno_uncertainty(c(wrong=.99, correct=.01), "entropy")

## ----binary-calibration-------------------------------------------------------
truth <- c(0,1,1,0,1,0,1,0,1,0,1,0)
p <- c(.05,.92,.70,.12,.82,.30,.63,.18,.95,.42,.66,.08)
cal <- pheno_probability_calibration(truth, p, bins=4)
cal$metrics
cal$calibration

## ----multiclass-calibration---------------------------------------------------
pr <- rbind(
  c(.80,.15,.05),
  c(.20,.65,.15),
  c(.08,.20,.72),
  c(.70,.20,.10),
  c(.22,.62,.16),
  c(.05,.25,.70),
  c(.55,.35,.10),
  c(.20,.55,.25),
  c(.10,.35,.55)
)
truth3 <- rep(c("healthy","chlorotic","necrotic"),3)
cal3 <- pheno_probability_calibration(
  truth3,
  pr,
  classes=c("healthy","chlorotic","necrotic"),
  bins=3
)
cal3$metrics
cal3$calibration

## ----threshold-concept--------------------------------------------------------
p_disease <- .72
if (p_disease >= .80) {
  "automatic intervention"
} else if (p_disease >= .50) {
  "manual review"
} else {
  "no flag"
}

## ----segmentation-thresholds--------------------------------------------------
img <- pheno_data("leaf_rgb")
truth_mask <- pheno_data("leaf_mask")
score_fun <- function(z) {
  exg <- pheno_rgb_indices(z,"ExG")[,,1]
  plogis(20*(exg-median(exg)))
}
pred <- pheno_segment_dl(img, score_fun, classes=c("background","leaf"), qc=FALSE)
leaf_p <- pred$probability[, , "leaf"]

do.call(rbind, lapply(c(.3,.5,.7), function(t) {
  data.frame(threshold=t, pheno_segmentation_metrics(truth_mask, leaf_p>=t))
}))

## ----mc-concept, eval=FALSE---------------------------------------------------
# # Conceptual outline for a custom model whose dropout layers remain active:
# # draws <- replicate(B, predict_probability(model, image, dropout_active=TRUE), simplify=FALSE)
# # pixel_sd <- apply(array_of_draws, c(1,2,3), sd)
# # mean_probability <- apply(array_of_draws, c(1,2,3), mean)

## ----qc-----------------------------------------------------------------------
pheno_qc(img)

