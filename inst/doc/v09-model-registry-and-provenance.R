## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse=TRUE, comment="#>")
library(OmniPhenoR)

## ----register-seg-------------------------------------------------------------
seg <- pheno_model_register(
  model_id="maize_canopy_unet_v1",
  task="semantic_segmentation",
  architecture="unet_small",
  classes=c("soil", "vegetation"),
  input_size=c(512,512),
  normalization=list(scale="unit_rgb"),
  training_dataset="2026 teaching metadata example",
  engine="torch",
  seed=901,
  device="cpu",
  loss="cross_entropy",
  optimizer="Adam",
  augmentation=list(operations=c("flip_h","rotate90")),
  validation_metrics=list(dice=.91, iou=.84),
  license="example only",
  citation="example only",
  provenance=list(split_by="plot_id", external_test="field_B"),
  overwrite=TRUE
)
seg

## ----registry-----------------------------------------------------------------
pheno_model_registry()
pheno_model_registry("segment")
pheno_model_info("maize_canopy_unet_v1")

## ----register-classifier------------------------------------------------------
pheno_model_register(
  "bean_symptom_cnn_v2",
  task="classification",
  architecture="cnn_small",
  classes=c("healthy", "chlorotic", "necrotic"),
  input_size=c(256,256),
  engine="torch",
  seed=902,
  loss="cross_entropy",
  optimizer="Adam",
  provenance=list(split_by="plant_id"),
  overwrite=TRUE
)
pheno_model_registry("class")

## ----weights-hash-------------------------------------------------------------
f <- tempfile(fileext=".bin")
writeBin(as.raw(1:20), f)
with_hash <- pheno_model_register(
  "hash_demo",
  task="classification",
  architecture="external",
  classes=c("A","B"),
  weights_path=f,
  provenance=list(note="synthetic bytes for documentation"),
  overwrite=TRUE
)
with_hash$weights_hash
unlink(f)

## ----save-light---------------------------------------------------------------
f <- tempfile(fileext=".rds")
pheno_model_save(seg, f, include_model=FALSE)
loaded <- pheno_model_load(f, register=FALSE)
loaded
unlink(f)

## ----save-torch, eval=FALSE---------------------------------------------------
# net <- pheno_unet(3,2,base_channels=8)
# rec <- pheno_model_register(
#   "leaf_unet_live",
#   "semantic_segmentation",
#   "unet_small",
#   classes=c("background","leaf"),
#   engine="torch",
#   model=net,
#   overwrite=TRUE
# )
# pheno_model_save(rec, "leaf_unet_live.rds", include_model=TRUE)

## ----provenance-fields--------------------------------------------------------
seg$provenance
seg$validation_metrics

## ----model-id-predict---------------------------------------------------------
pheno_model_register(
  "function_leaf_v1",
  task="semantic_segmentation",
  architecture="function_adapter",
  classes=c("background","leaf"),
  engine="native",
  model=function(z) matrix(.9, dim(z)[1], dim(z)[2]),
  provenance=list(purpose="API demonstration"),
  overwrite=TRUE
)

p <- pheno_predict(
  pheno_data("leaf_rgb"),
  "function_leaf_v1"
)
p$model_id
p$classes

## ----fit-concept, eval=FALSE--------------------------------------------------
# fit <- pheno_train(
#   data,
#   split=split,
#   epochs=30,
#   seed=42,
#   model_id="leaf_unet_v3"
# )
# fit$history
# fit$provenance

## ----package-audit------------------------------------------------------------
a <- pheno_audit()
a$R
a$package
subset(a$capabilities, grepl("learning|torch|class", capability))

