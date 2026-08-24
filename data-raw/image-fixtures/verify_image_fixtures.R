# Verify physical image fixtures from the OmniPhenoR source tree.
# Developer script; run from the package root.

root <- normalizePath(".", winslash = "/", mustWork = TRUE)
img <- file.path(root, "inst", "extdata", "images")
truth <- file.path(root, "inst", "extdata", "truth")

stopifnot(dir.exists(img), dir.exists(truth))

meta <- read.csv(file.path(truth, "image_metadata.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(meta) == 10L)
stopifnot(!anyDuplicated(meta$file))
stopifnot(all(file.exists(file.path(img, meta$file))))

ck <- pheno_checksum(file.path(img, meta$file))
stopifnot(identical(unname(ck$sha256), unname(meta$sha256)))

scale_truth <- read.csv(file.path(truth, "scale_truth.csv"), stringsAsFactors = FALSE)
sc <- pheno_calibrate_scale(
  scale_truth$pixel_distance,
  scale_truth$known_distance,
  scale_truth$unit
)
stopifnot(isTRUE(all.equal(sc$units_per_pixel, 0.1, tolerance = 1e-12)))
stopifnot(isTRUE(all.equal(sc$pixels_per_unit, 10, tolerance = 1e-12)))

det <- pheno_from_yolo(
  file.path(truth, "canopy_boxes_yolo.txt"),
  image_width = 256,
  image_height = 192,
  class_map = "plant",
  image_id = "canopy_rgb"
)
boxes <- read.csv(file.path(truth, "canopy_boxes.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(det$data) == nrow(boxes))
stopifnot(isTRUE(all.equal(det$data$xmin, boxes$xmin, tolerance = 1e-6)))
stopifnot(isTRUE(all.equal(det$data$ymin, boxes$ymin, tolerance = 1e-6)))
stopifnot(isTRUE(all.equal(det$data$xmax, boxes$xmax, tolerance = 1e-6)))
stopifnot(isTRUE(all.equal(det$data$ymax, boxes$ymax, tolerance = 1e-6)))

if (requireNamespace("magick", quietly = TRUE)) {
  x <- pheno_read(file.path(img, "leaf_rgb.png"), engine = "magick")
  stopifnot(identical(dim(x), c(160L, 192L, 3L)))

  lm <- pheno_read(file.path(img, "leaf_mask.png"), engine = "magick")[,,1] > 0.5
  dm <- pheno_read(file.path(img, "lesion_mask.png"), engine = "magick")[,,1] > 0.5
  lt <- read.csv(file.path(truth, "leaf_truth.csv"), stringsAsFactors = FALSE)
  stopifnot(sum(lm) == lt$leaf_area_px)
  stopifnot(sum(dm) == lt$lesion_area_px)

  chart <- pheno_read(file.path(img, "rgb_reference_chart.png"), engine = "magick")
  ref <- read.csv(file.path(truth, "rgb_reference_values.csv"), stringsAsFactors = FALSE)
  for (i in seq_len(nrow(ref))) {
    observed <- unname(chart[ref$center_y[i] + 1L, ref$center_x[i] + 1L, ])
    target <- unname(as.numeric(ref[i, c("R_unit","G_unit","B_unit")]))
    stopifnot(isTRUE(all.equal(observed, target, tolerance = 1e-12)))
  }
}

if (requireNamespace("terra", quietly = TRUE)) {
  z <- pheno_read(file.path(img, "multi_leaf_instances.tif"), engine = "terra")
  stopifnot(terra::nrow(z) == 192L, terra::ncol(z) == 256L, terra::nlyr(z) == 1L)
  labs <- sort(unique(as.numeric(terra::values(z, mat = FALSE))))
  stopifnot(identical(as.integer(labs), 0:5))

  t <- pheno_read(file.path(img, "tiny_leaf.tif"), engine = "terra")
  stopifnot(terra::nrow(t) == 96L, terra::ncol(t) == 96L, terra::nlyr(t) == 3L)
}

message("IMAGE FIXTURE VERIFICATION PASSED")
