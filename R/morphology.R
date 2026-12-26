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
#' @details
#' Perimeter is estimated with the Crofton formula, not by counting exposed
#' pixel edges. Counting 4-neighbour edges overestimates the perimeter of a
#' large disc by a factor of about `4/pi`, so a perfect disc would score a
#' circularity of only about 0.62. Here, boundary transitions are counted
#' along scan lines in eight directions (steps `(0,1)`, `(1,2)`, `(1,1)`,
#' `(2,1)`, `(1,0)`, `(2,-1)`, `(1,-1)`, `(1,-2)`); for each direction the
#' transition count divided by the step length estimates the Crofton
#' intersection integral, and the perimeter is half its trapezoidal integral
#' over direction angle in `[0, pi)`. This converges to the Euclidean
#' perimeter for large smooth shapes (a disc of radius 40 px recovers
#' `2*pi*r` within about 0.5%, circularity about 0.99) and also counts hole
#' boundaries. It is still a discretisation estimator: axis-aligned squares
#' are underestimated by roughly 2--6% (more for very small objects), and
#' one-pixel-wide structures are underestimated, so `circularity` is capped
#' at 1 and shape values for objects of a few pixels should not be
#' over-interpreted.
#'
#' `aspect_ratio` is the ratio of the ellipse major to minor axis
#' (`major_axis_px / minor_axis_px`, always `>= 1` when defined) and is
#' therefore invariant to object rotation. The axis-aligned bounding-box
#' ratio is reported separately as `bbox_aspect_ratio`
#' (`bbox_width_px / bbox_height_px`); the two coincide only for
#' axis-aligned objects. `aspect_ratio` is `NA` for degenerate objects with
#' a zero minor axis (single pixel or straight line of pixels).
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
    # Crop to the object bounding box (perimeter is translation invariant);
    # the Crofton estimator pads with background itself.
    pm <- lab[min(ij[,1]):max(ij[,1]), min(ij[,2]):max(ij[,2]), drop=FALSE] == id
    perimeter <- .pheno_perimeter_crofton(pm)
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
      circularity=if (perimeter>0) min(1, 4*pi*area/perimeter^2) else NA_real_,
      aspect_ratio=if (minor>0) major/minor else NA_real_,
      bbox_aspect_ratio=if (h>0) w/h else NA_real_,
      eccentricity=eccentricity,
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

# Crofton perimeter estimator ----------------------------------------------
# P = (1/2) * integral over theta in [0, pi) of [integral over offset p of
# n(theta, p) dp] dtheta, where n is the number of boundary intersections of
# the scan line with direction theta at offset p. For a scan direction given
# by a lattice step d, adjacent scan lines through pixel centres are
# 1/|d| apart, so sum over lines of n = |d| * integral n dp, and the number
# of foreground/background transitions between pixels separated by d,
# summed over all lines, equals sum over lines of n. Hence each direction
# contributes transitions/|d|, integrated over theta by the trapezoidal
# rule on the eight direction angles.
.pheno_perimeter_crofton <- function(pm) {
  dirs <- list(c(0L,1L), c(1L,2L), c(1L,1L), c(2L,1L),
               c(1L,0L), c(2L,-1L), c(1L,-1L), c(1L,-2L))
  nr <- nrow(pm); nc <- ncol(pm); pad <- 4L
  p <- matrix(FALSE, nr + 2L*pad, nc + 2L*pad)
  p[(pad+1L):(pad+nr), (pad+1L):(pad+nc)] <- pm
  ii <- 3L:(nr + 6L); jj <- 3L:(nc + 6L)
  a <- p[ii, jj, drop=FALSE]
  ang <- vapply(dirs, function(d) atan2(d[1], d[2]) %% pi, numeric(1))
  o <- order(ang); dirs <- dirs[o]; ang <- ang[o]; k <- length(dirs)
  # Trapezoidal weights for a periodic integral over [0, pi).
  w <- vapply(seq_len(k), function(i) {
    prev <- if (i == 1L) ang[k] - pi else ang[i-1L]
    nxt <- if (i == k) ang[1L] + pi else ang[i+1L]
    (nxt - prev) / 2
  }, numeric(1))
  total <- 0
  for (i in seq_len(k)) {
    d <- dirs[[i]]
    transitions <- sum(a != p[ii + d[1], jj + d[2], drop=FALSE])
    total <- total + w[i] * transitions / sqrt(sum(d^2))
  }
  total / 2
}
