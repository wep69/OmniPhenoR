fixture_file <- function(group, name) {
  p <- system.file("extdata", group, name, package = "OmniPhenoR")
  if (!nzchar(p)) {
    p <- testthat::test_path("..", "..", "inst", "extdata", group, name)
  }
  p
}

test_that("physical image fixtures and truth files are installed", {
  meta <- read.csv(fixture_file("truth", "image_metadata.csv"), stringsAsFactors = FALSE)
  expect_equal(nrow(meta), 10L)
  expect_identical(anyDuplicated(meta$file), 0L)
  expect_true(all(file.exists(vapply(meta$file, function(z) fixture_file("images", z), character(1)))))
})

test_that("fixture SHA-256 hashes are stable", {
  meta <- read.csv(fixture_file("truth", "image_metadata.csv"), stringsAsFactors = FALSE)
  files <- vapply(meta$file, function(z) fixture_file("images", z), character(1))
  ck <- pheno_checksum(files)
  expect_identical(unname(ck$sha256), unname(meta$sha256))
})

test_that("scale fixture has exact physical calibration truth", {
  tr <- read.csv(fixture_file("truth", "scale_truth.csv"), stringsAsFactors = FALSE)
  sc <- pheno_calibrate_scale(tr$pixel_distance, tr$known_distance, tr$unit)
  expect_equal(sc$units_per_pixel, 0.1, tolerance = 1e-12)
  expect_equal(sc$pixels_per_unit, 10, tolerance = 1e-12)
})

test_that("YOLO fixture round-trips to exact canopy boxes", {
  tr <- read.csv(fixture_file("truth", "canopy_boxes.csv"), stringsAsFactors = FALSE)
  det <- pheno_from_yolo(
    fixture_file("truth", "canopy_boxes_yolo.txt"),
    image_width = 256,
    image_height = 192,
    class_map = "plant",
    image_id = "canopy_rgb"
  )
  expect_equal(nrow(det$data), 12L)
  expect_equal(det$data$xmin, tr$xmin, tolerance = 1e-6)
  expect_equal(det$data$ymin, tr$ymin, tolerance = 1e-6)
  expect_equal(det$data$xmax, tr$xmax, tolerance = 1e-6)
  expect_equal(det$data$ymax, tr$ymax, tolerance = 1e-6)

  met <- pheno_detection_metrics(det, det)
  expect_equal(met$summary$precision, 1)
  expect_equal(met$summary$recall, 1)
  expect_equal(met$summary$mean_iou, 1)
  expect_equal(met$summary$count_bias, 0)
})

test_that("PNG file I/O reproduces exact masks and RGB patches", {
  skip_if_not_installed("magick")

  x <- pheno_read(fixture_file("images", "leaf_rgb.png"), engine = "magick")
  expect_identical(dim(x), c(160L, 192L, 3L))

  leaf <- pheno_read(fixture_file("images", "leaf_mask.png"), engine = "magick")[,,1] > 0.5
  lesion <- pheno_read(fixture_file("images", "lesion_mask.png"), engine = "magick")[,,1] > 0.5
  tr <- read.csv(fixture_file("truth", "leaf_truth.csv"), stringsAsFactors = FALSE)
  expect_equal(sum(leaf), tr$leaf_area_px)
  expect_equal(sum(lesion), tr$lesion_area_px)
  expect_equal(100 * sum(lesion) / sum(leaf), tr$severity_percent, tolerance = 1e-12)

  chart <- pheno_read(fixture_file("images", "rgb_reference_chart.png"), engine = "magick")
  ref <- read.csv(fixture_file("truth", "rgb_reference_values.csv"), stringsAsFactors = FALSE)
  for (i in seq_len(nrow(ref))) {
    observed <- unname(chart[ref$center_y[i] + 1L, ref$center_x[i] + 1L, ])
    target <- unname(as.numeric(ref[i, c("R_unit","G_unit","B_unit")]))
    expect_equal(observed, target, tolerance = 1e-12)
  }
})

test_that("TIFF file I/O preserves instance labels and RGB band count", {
  skip_if_not_installed("terra")

  z <- pheno_read(fixture_file("images", "multi_leaf_instances.tif"), engine = "terra")
  expect_equal(terra::nrow(z), 192L)
  expect_equal(terra::ncol(z), 256L)
  expect_equal(terra::nlyr(z), 1L)
  labs <- sort(unique(as.numeric(terra::values(z, mat = FALSE))))
  expect_identical(as.integer(labs), 0:5)

  t <- pheno_read(fixture_file("images", "tiny_leaf.tif"), engine = "terra")
  expect_equal(terra::nrow(t), 96L)
  expect_equal(terra::ncol(t), 96L)
  expect_equal(terra::nlyr(t), 3L)
})
