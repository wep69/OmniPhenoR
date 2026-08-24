knitr::opts_chunk$set(collapse=TRUE, comment="#>", fig.width=7, fig.height=5)

m1 <- matrix(FALSE, 60, 80)
m1[8:35, 10:40] <- TRUE
m2 <- matrix(FALSE, 60, 80)
m2[25:55, 45:72] <- TRUE

inst <- pheno_instances(
  list(m1, m2),
  classes = c("leaf", "leaf"),
  confidence = c(.98, .94),
  image_id = "plant_A"
)
inst

pheno_morphology(inst)

mock_instance_model <- function(img) {
  a <- matrix(FALSE, 64, 64)
  b <- matrix(FALSE, 64, 64)
  a[8:32, 5:30] <- TRUE
  b[28:58, 35:60] <- TRUE
  list(
    masks = list(a, b),
    classes = c("leaf", "leaf"),
    confidence = c(.93, .87)
  )
}

pred <- pheno_segment_instances(
  matrix(0, 64, 64),
  model = mock_instance_model,
  image_id = "plant_B"
)
pred

pheno_merge_instances(pred, pred, iou_threshold=.8)

leaf <- matrix(FALSE, 50, 50)
leaf[5:45, 5:45] <- TRUE
lesion <- matrix(FALSE, 50, 50)
lesion[15:25, 18:30] <- TRUE

leaf_i <- pheno_instances(list(leaf), "leaf", 1)
lesion_i <- pheno_instances(list(lesion), "lesion", 1)

pheno_disease_instances(leaf_i, lesion_i)

traits <- pheno_morphology(inst)
traits$plant_id <- "plant_A"

pheno_aggregate_traits(
  traits,
  by = "plant_id",
  traits = c("area_px", "circularity"),
  functions = c("mean", "median", "sum")
)
