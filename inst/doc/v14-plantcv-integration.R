pheno_plantcv(task = "status")
pheno_backend_info("plantcv")

plantcv_like <- function(img) {
  # In a real study this function may call PlantCV through reticulate.
  pheno_segment(img, index = "ExG")
}

pred <- pheno_plantcv_segment(
  pheno_data("leaf_rgb"),
  adapter = plantcv_like,
  image_id = "leaf_001"
)
pred

pheno_morphology(pred$mask)

pheno_plantcv_segment(
  "leaf_photo.png",
  object_type = "light",
  image_id = "plant_17_leaf_03"
)

pheno_python_require("plantcv", action = "declare")
pheno_python_validate("plantcv", initialize = TRUE)

truth <- pheno_data("leaf_mask")
img <- pheno_data("leaf_rgb")

native <- pheno_segment(img, "ExG")
plantcv_demo <- pheno_plantcv_segment(img, adapter = plantcv_like)

pheno_compare_segmentation(
  truth,
  native = native,
  plantcv = plantcv_demo
)

pheno_compare_segmentation(
  truth,
  native = native,
  plantcv = plantcv_demo,
  phenotype_fun = mean
)

pheno_plantcv_morphology(img, adapter = plantcv_like)

plantcv_adapter <- function(path) {
  # reticulate::source_python("analysis/plantcv_pipeline.py")
  # output <- plantcv_pipeline(path)
  # convert output to a binary matrix
  output
}

pred <- pheno_plantcv_segment(
  "data/plant_001.png",
  adapter = plantcv_adapter
)
