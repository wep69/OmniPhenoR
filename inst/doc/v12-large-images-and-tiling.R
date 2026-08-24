## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)
library(OmniPhenoR)

## ----tile-rgb-----------------------------------------------------------------
img <- pheno_data("leaf_rgb")
tt <- pheno_tile(
  img,
  tile_size=c(48,64),
  overlap=8,
  pad=TRUE
)
tt
head(tt$index)

## ----reconstruction-----------------------------------------------------------
reconstructed <- pheno_merge_tiles(tt)
max(abs(reconstructed - img))

## ----logical-mask-------------------------------------------------------------
mask <- pheno_data("leaf_mask")
mt <- pheno_tile(mask, tile_size=32, overlap=8)
mask_back <- pheno_merge_tiles(mt, logical_output=TRUE)
mean(mask_back == mask)

## ----padding------------------------------------------------------------------
tp <- pheno_tile(
  pheno_data("leaf_gray"),
  tile_size=c(35,37),
  overlap=c(5,7),
  pad=TRUE,
  pad_value=0
)
tail(tp$index)

## ----no-padding---------------------------------------------------------------
tn <- pheno_tile(
  pheno_data("leaf_gray"),
  tile_size=35,
  overlap=5,
  pad=FALSE
)
sapply(tn$tiles, function(z) paste(dim(z), collapse="x"))[1:4]

## ----tiled-prediction---------------------------------------------------------
mock <- function(z) {
  exg <- pheno_rgb_indices(z,"ExG")[,,1]
  plogis(20*(exg-median(exg)))
}

pred <- pheno_predict_tiles(
  img,
  model=mock,
  tile_size=c(48,64),
  overlap=8,
  classes=c("background","leaf"),
  threshold=.5,
  device="cpu"
)
pred
range(pred$probability)

## ----canopy-------------------------------------------------------------------
canopy <- pheno_data("canopy_rgb")
ct <- pheno_tile(canopy, tile_size=c(40,40), overlap=10)
ct

## ----spatial-concept, eval=FALSE----------------------------------------------
# # Conceptual production sequence:
# # raster <- pheno_read("orthomosaic.tif")
# # prediction <- pheno_predict_tiles(rgb_array, trained_model, tile_size=512, overlap=64)
# # prediction_raster <- convert_prediction_to_spatraster(prediction, raster_geometry)
# # plot_traits <- pheno_spatial_extract(prediction_raster, plot_polygons)

## ----multiclass-concept-------------------------------------------------------
truth <- pheno_data("leaf_mask")
lesion <- pheno_data("lesion_mask")

multi_fun <- function(z) {
  h <- dim(z)[1]; w <- dim(z)[2]
  # A real tiled adapter would compute probabilities from the tile itself.
  array(rep(c(.7,.2,.1), h*w), c(h,w,3))
}

## ----benchmark----------------------------------------------------------------
pheno_benchmark(
  img,
  list(
    tile_32=function(z) pheno_merge_tiles(pheno_tile(z,32,overlap=4)),
    tile_48=function(z) pheno_merge_tiles(pheno_tile(z,48,overlap=8))
  ),
  repetitions=1,
  device="cpu"
)

## ----validation---------------------------------------------------------------
pheno_validate("tiling")

