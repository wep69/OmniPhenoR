#' Read an image or raster for phenotyping
#'
#' Reads common photographic formats through `magick` and geospatial rasters
#' through `terra`. The function performs no hidden downloads.
#'
#' @param path Existing file path.
#' @param engine `"auto"`, `"magick"`, or `"terra"`.
#' @return An RGB array for photographic files or a `SpatRaster` for spatial rasters.
#' @export
#' @examples
#' f <- tempfile(fileext = ".rds")
#' saveRDS(pheno_data("leaf_rgb"), f)
#' identical(readRDS(f), pheno_data("leaf_rgb"))
#' if (requireNamespace("magick", quietly = TRUE)) {
#'   p <- system.file("logo", "Rlogo.png", package = "png")
#'   if (nzchar(p)) p
#' }
#' pheno_capabilities()[c("capability","available")]
pheno_read <- function(path, engine = c("auto","magick","terra")) {
  engine <- match.arg(engine)
  if (!file.exists(path)) stop("File does not exist: ", path, call. = FALSE)
  ext <- tolower(tools::file_ext(path))
  if (engine == "auto") engine <- if (ext %in% c("tif","tiff","grd","img","vrt")) "terra" else "magick"
  if (engine == "terra") {
    if (!.pheno_pkg_available("terra")) stop("Install terra to read spatial rasters.", call. = FALSE)
    return(terra::rast(path))
  }
  if (!.pheno_pkg_available("magick")) stop("Install magick to read photographic images.", call. = FALSE)
  im <- magick::image_read(path)
  # Decode through image_raster(): some ImageMagick 6 builds return corrupted
  # or inconsistently scaled buffers from image_data() for plain 8-bit PNG
  # sources, while image_raster() reproduces the file exactly.
  ras <- magick::image_raster(im)
  w <- max(ras$x); h <- max(ras$y)
  rgbm <- grDevices::col2rgb(ras$col)
  dim(rgbm) <- c(3, w, h)
  out <- array(NA_real_, c(h, w, 3), dimnames = list(NULL, NULL, c("R", "G", "B")))
  for (k in 1:3) out[, , k] <- t(rgbm[k, , ]) / 255
  out
}
