#' Calibrate physical image scale
#'
#' @param pixel_distance Distance in pixels between two reference points.
#' @param known_distance Known physical distance between those points.
#' @param unit Character unit label, for example `"mm"`.
#' @return A `pheno_scale` object containing units per pixel and pixels per unit.
#' @export
#' @examples
#' pheno_calibrate_scale(100, 50, "mm")
#' pheno_calibrate_scale(250, 10, "cm")
#' pheno_calibrate_scale(sqrt(100^2 + 50^2), 20, "mm")
pheno_calibrate_scale <- function(pixel_distance, known_distance, unit = "mm") {
  stopifnot(length(pixel_distance)==1L, length(known_distance)==1L,
            is.finite(pixel_distance), pixel_distance > 0,
            is.finite(known_distance), known_distance > 0)
  structure(list(
    units_per_pixel = known_distance / pixel_distance,
    pixels_per_unit = pixel_distance / known_distance,
    unit = unit,
    pixel_distance = pixel_distance,
    known_distance = known_distance
  ), class = "pheno_scale")
}

#' Apply simple channel-wise RGB reference calibration
#'
#' Estimates multiplicative channel gains from an observed reference patch to
#' user-supplied target RGB values and applies those gains to the input image.
#' It is intentionally transparent and is not a substitute for a complete
#' radiometric calibration protocol.
#'
#' @param x RGB input accepted by `pheno_rgb_indices()`.
#' @param observed Length-three observed RGB reference values.
#' @param target Length-three target RGB values on the same scale.
#' @param clip Optional numeric length-two clipping limits.
#' @return Calibrated RGB input in the same broad representation as `x`.
#' @export
#' @examples
#' img <- pheno_data("leaf_rgb"); cal <- pheno_calibrate_rgb(img, c(.8,.78,.75), c(.9,.9,.9)); 
#'     dim(cal)
#' pheno_calibrate_rgb(data.frame(R=.4,G=.5,B=.3), c(.8,.8,.8), c(1,1,1))
#' pheno_calibrate_rgb(list(R=c(.2,.3),G=c(.5,.6),B=c(.1,.2)), c(.5,.5,.5), c(.6,.6,.6))
pheno_calibrate_rgb <- function(x, observed, target, clip = NULL) {
  if (length(observed)!=3L || length(target)!=3L || any(!is.finite(observed)) || any(observed==0)) {
    stop("observed and target must be finite RGB vectors of length three; observed values must be nonzero.", call.=FALSE)
  }
  u <- .pheno_rgb_unpack(x)
  gain <- target / observed
  vals <- list(R=u$R*gain[1], G=u$G*gain[2], B=u$B*gain[3])
  if (!is.null(clip)) vals <- lapply(vals, function(v) pmin(pmax(v,clip[1]),clip[2]))
  if (u$template$kind == "table") return(tibble::as_tibble(vals))
  if (u$template$kind == "array") {
    out <- array(NA_real_, c(u$template$dim,3), dimnames=list(NULL,NULL,c("R","G","B")))
    for (k in 1:3) out[,,k] <- matrix(vals[[k]], nrow=u$template$dim[1], ncol=u$template$dim[2])
    return(out)
  }
  out <- rep(u$template$x,3); names(out)<-c("R","G","B"); terra::values(out)<-do.call(cbind,vals); out
}
