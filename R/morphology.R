#' Measure morphology of connected objects in a binary mask
#'
#' Calculates object area, perimeter, bounding dimensions, centroid, equivalent
#' diameter, circularity, aspect ratio, and ellipse-based eccentricity. Physical
#' scale is propagated when a `pheno_calibrate_scale()` object is supplied.
#'
#' @param mask Logical or binary matrix.
#' @param scale Optional `pheno_scale` object.
#' @param connectivity Four- or eight-neighbour component connectivity.
#' @param min_size Minimum object area in pixels.
#' @return A tibble with one row per connected object.
#' @export
#' @examples
#' pheno_morphology(pheno_data("leaf_mask"))
#' sc <- pheno_calibrate_scale(100, 50, "mm"); pheno_morphology(pheno_data("leaf_mask"), scale=sc)
#' m <- matrix(FALSE,20,20); m[3:7,2:8] <- TRUE; m[12:18,12:17] <- TRUE; pheno_morphology(m)
pheno_morphology <- function(mask, scale = NULL, connectivity = c(8L,4L), min_size = 1L) {
  if (inherits(mask, "pheno_instances")) {
    rows <- lapply(seq_along(mask$masks), function(i) {
      z <- pheno_morphology(mask$masks[[i]], scale = scale, connectivity = connectivity, min_size = min_size)
      if (!nrow(z)) return(NULL)
      z <- z[which.max(z$area_px), , drop = FALSE]
      z$instance_id <- mask$data$object_id[i]
      z$class <- mask$data$class[i]
      z$confidence <- mask$data$confidence[i]
      z
    })
    rows <- rows[!vapply(rows, is.null, logical(1))]
    if (!length(rows)) return(tibble::tibble())
    out <- do.call(rbind, rows)
    return(out[, c("instance_id", "class", "confidence", setdiff(names(out), c("instance_id", "class", "confidence"))), drop = FALSE])
  }
  mask <- as.matrix(mask) != 0
  mask[is.na(mask)] <- FALSE
  connectivity <- as.integer(match.arg(as.character(connectivity),c("8","4")))
  lab <- .pheno_connected_components(mask, connectivity)
  ids <- sort(unique(lab[lab>0]))
  if (!length(ids)) return(tibble::tibble())
  rows <- lapply(ids, function(id) {
    ij <- which(lab==id, arr.ind=TRUE)
    area <- nrow(ij)
    if (area < min_size) return(NULL)
    # 4-neighbour perimeter in pixel-edge units
    pm <- lab==id
    up <- rbind(FALSE, pm[-nrow(pm),,drop=FALSE]); down <- rbind(pm[-1,,drop=FALSE],FALSE)
    left <- cbind(FALSE, pm[,-ncol(pm),drop=FALSE]); right <- cbind(pm[,-1,drop=FALSE],FALSE)
    perimeter <- sum(pm & !up)+sum(pm & !down)+sum(pm & !left)+sum(pm & !right)
    h <- diff(range(ij[,1]))+1; w <- diff(range(ij[,2]))+1
    covm <- if (nrow(ij)>2) stats::cov(cbind(ij[,2],ij[,1])) else diag(0,2)
    ev <- sort(pmax(eigen(covm, symmetric=TRUE, only.values=TRUE)$values,0), decreasing=TRUE)
    eccentricity <- if (ev[1] > 0) sqrt(max(0,1-ev[2]/ev[1])) else 0
    major <- 4*sqrt(ev[1]); minor <- 4*sqrt(ev[2])
    tibble::tibble(
      object_id=id, area_px=area, perimeter_px=perimeter,
      centroid_x=mean(ij[,2]), centroid_y=mean(ij[,1]),
      bbox_width_px=w, bbox_height_px=h,
      equivalent_diameter_px=2*sqrt(area/pi),
      circularity=if (perimeter>0) 4*pi*area/perimeter^2 else NA_real_,
      aspect_ratio=if (h>0) w/h else NA_real_, eccentricity=eccentricity,
      major_axis_px=major, minor_axis_px=minor
    )
  })
  out <- do.call(rbind, rows[!vapply(rows,is.null,logical(1))])
  if (is.null(out)) return(tibble::tibble())
  if (!is.null(scale)) {
    if (!inherits(scale,"pheno_scale")) stop("scale must come from pheno_calibrate_scale().", call.=FALSE)
    s <- scale$units_per_pixel
    out$area <- out$area_px*s^2; out$perimeter <- out$perimeter_px*s
    out$equivalent_diameter <- out$equivalent_diameter_px*s
    out$major_axis <- out$major_axis_px*s; out$minor_axis <- out$minor_axis_px*s
    attr(out,"physical_unit") <- scale$unit
  }
  out
}
