## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)
library(OmniPhenoR)

## ----registry-empty-----------------------------------------------------------
pheno_model_registry()
pheno_model_capabilities()

## ----device-------------------------------------------------------------------
pheno_device("auto")
pheno_device("cpu")

## ----dataset------------------------------------------------------------------
img <- pheno_data("leaf_rgb")
mask <- pheno_data("leaf_mask")

images <- replicate(8, img, simplify=FALSE)
masks <- replicate(8, mask, simplify=FALSE)
plant_id <- rep(paste0("plant_", 1:4), each=2)

ds <- pheno_dl_dataset(
  images = images,
  targets = masks,
  ids = paste0("image_", seq_along(images)),
  groups = plant_id,
  task = "semantic_segmentation",
  metadata = data.frame(
    treatment = rep(c("control", "stress"), each=4),
    acquisition = rep(c("day_1", "day_2"), 4)
  )
)

ds

## ----split--------------------------------------------------------------------
sp <- pheno_dl_split(
  ds,
  proportions = c(train=.50, validation=.25, test=.25),
  seed = 2026
)
sp

intersect(sp$groups$train, sp$groups$validation)
intersect(sp$groups$train, sp$groups$test)
intersect(sp$groups$validation, sp$groups$test)

## ----augmentation-geometry----------------------------------------------------
aug <- pheno_dl_augment(
  img,
  target = mask,
  operations = c("flip_h", "rotate90"),
  probability = 1,
  seed = 13
)

aug$log
identical(dim(aug$image)[1:2], dim(aug$target))

## ----augmentation-color-------------------------------------------------------
aug_color <- pheno_dl_augment(
  img,
  operations = "brightness",
  probability = 1,
  phenotype_preserving = FALSE,
  seed = 14
)
aug_color$log

## ----unet, eval=FALSE---------------------------------------------------------
# net_seg <- pheno_unet(
#   in_channels = 3,
#   out_channels = 2,
#   base_channels = 8,
#   dropout = 0.1
# )
# net_seg

## ----cnn, eval=FALSE----------------------------------------------------------
# net_cls <- pheno_cnn(
#   in_channels = 3,
#   classes = 2,
#   base_channels = 8,
#   dropout = 0.2
# )
# net_cls

## ----function-model-----------------------------------------------------------
mock_leaf_probability <- function(z) {
  exg <- pheno_rgb_indices(z, "ExG")[, , 1]
  plogis(20 * (exg - median(exg)))
}

pred <- pheno_segment_dl(
  img,
  model = mock_leaf_probability,
  classes = c("background", "leaf"),
  threshold = 0.5
)

pred
range(pred$probability)
summary(as.vector(pred$uncertainty))

## ----unified------------------------------------------------------------------
p1 <- pheno_predict(
  img,
  model = function(z) c(healthy=.3, diseased=.7),
  task = "classification",
  classes = c("healthy", "diseased")
)
p1$prediction
p1$probability

p2 <- pheno_predict(
  img,
  model = mock_leaf_probability,
  task = "semantic_segmentation",
  classes = c("background", "leaf")
)
p2$engine

## ----register-----------------------------------------------------------------
rec <- pheno_model_register(
  model_id = "soybean_leaf_demo_v1",
  task = "semantic_segmentation",
  architecture = "unet_small",
  classes = c("background", "leaf"),
  input_size = c(256, 256),
  normalization = list(scale="unit_rgb"),
  training_dataset = "synthetic teaching example",
  engine = "torch",
  seed = 2026,
  device = "cpu",
  loss = "cross_entropy",
  optimizer = "Adam",
  augmentation = list(operations=c("flip_h", "rotate90")),
  validation_metrics = list(dice=NA_real_),
  license = "teaching example only",
  citation = "not applicable",
  provenance = list(split_by="plant_id"),
  overwrite = TRUE
)
rec
pheno_model_registry("segment")

## ----roundtrip----------------------------------------------------------------
f <- tempfile(fileext=".rds")
pheno_model_save(rec, f, include_model=FALSE)
loaded <- pheno_model_load(f, register=FALSE)
loaded$model_id
loaded$provenance
unlink(f)

## ----train, eval=FALSE--------------------------------------------------------
# fit <- pheno_train(
#   ds,
#   split = sp,
#   architecture = "unet_small",
#   epochs = 20,
#   learning_rate = 1e-3,
#   base_channels = 8,
#   dropout = 0.1,
#   augmentation = list(
#     operations = c("flip_h", "flip_v", "rotate90"),
#     probability = 0.5
#   ),
#   device = "auto",
#   seed = 2026,
#   model_id = "soybean_leaf_unet_2026"
# )
# fit$history

