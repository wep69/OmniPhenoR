## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)
library(OmniPhenoR)

## ----dataset------------------------------------------------------------------
img <- pheno_data("leaf_rgb")
images <- replicate(24, img, simplify=FALSE)

meta <- data.frame(
  plant_id = rep(paste0("P", sprintf("%02d", 1:12)), each=2),
  genotype = rep(rep(c("G1", "G2", "G3"), each=4), each=2),
  environment = rep(c("E1", "E2"), each=12),
  date = rep(c("D1", "D2"), 12)
)
labels <- rep(c("healthy", "diseased"), 12)

ds <- pheno_dl_dataset(
  images=images,
  targets=labels,
  groups=meta$plant_id,
  task="classification",
  metadata=meta
)
ds

## ----plant-split--------------------------------------------------------------
sp_plant <- pheno_dl_split(
  ds,
  proportions=c(train=.60, validation=.20, test=.20),
  seed=120
)
sp_plant

length(intersect(sp_plant$groups$train, sp_plant$groups$test))

## ----genotype-split-----------------------------------------------------------
sp_genotype <- pheno_dl_split(
  ds,
  group=meta$genotype,
  proportions=c(train=.50, validation=.25, test=.25),
  seed=121
)
sp_genotype$groups

## ----environment-counts-------------------------------------------------------
table(meta$environment, meta$plant_id)

## ----augment------------------------------------------------------------------
a <- pheno_dl_augment(
  img,
  operations=c("flip_h", "flip_v", "rotate90"),
  probability=.7,
  seed=2026
)
a$log

## ----color-guard--------------------------------------------------------------
err <- try(
  pheno_dl_augment(img, operations="brightness", probability=1),
  silent=TRUE
)
class(err)

## ----color-explicit-----------------------------------------------------------
a2 <- pheno_dl_augment(
  img,
  operations=c("brightness", "noise"),
  probability=.5,
  phenotype_preserving=FALSE,
  seed=2027
)
a2$log

## ----seg-data-----------------------------------------------------------------
mask <- pheno_data("leaf_mask")
seg_ds <- pheno_dl_dataset(
  replicate(8, img, simplify=FALSE),
  replicate(8, mask, simplify=FALSE),
  groups=paste0("plant_", 1:8),
  task="semantic_segmentation"
)
seg_sp <- pheno_dl_split(seg_ds, seed=88)
seg_sp

## ----seg-train, eval=FALSE----------------------------------------------------
# fit <- pheno_train(
#   seg_ds,
#   split=seg_sp,
#   architecture="unet_small",
#   epochs=25,
#   base_channels=8,
#   learning_rate=1e-3,
#   augmentation=list(
#     operations=c("flip_h", "flip_v", "rotate90"),
#     probability=.5
#   ),
#   device="auto",
#   seed=88,
#   model_id="leaf_segmentation_v1"
# )

## ----cls-train, eval=FALSE----------------------------------------------------
# cls_fit <- pheno_train(
#   ds,
#   split=sp_plant,
#   architecture="cnn_small",
#   classes=c("healthy", "diseased"),
#   epochs=25,
#   base_channels=8,
#   dropout=.2,
#   device="auto",
#   seed=120,
#   model_id="leaf_classifier_v1"
# )

## ----stratified---------------------------------------------------------------
sp_strat <- pheno_dl_split(
  ds,
  proportions=c(.6,.2,.2),
  seed=77,
  stratify=labels
)
sp_strat

## ----tiles--------------------------------------------------------------------
tt <- pheno_tile(img, tile_size=c(48,64), overlap=8)
head(tt$index)

## ----phenotype-comparison-----------------------------------------------------
truth <- pheno_data("leaf_mask")
classical <- pheno_segment(img, "ExG")
perfect <- pheno_prediction(truth)
pheno_compare_segmentation(
  truth,
  classical=classical,
  ideal=perfect,
  phenotype_fun=mean
)

## ----qc-----------------------------------------------------------------------
pheno_qc(img)

## ----frozen-validation--------------------------------------------------------
subset(pheno_validate("ml"), grepl("group split", check))

