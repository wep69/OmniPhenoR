#' Quantify symptomatic leaf area
#'
#' Calculates lesion area and severity from explicit leaf and lesion masks. When
#' only an RGB image is supplied, leaf and lesion masks can be generated from
#' user-declared RGB indices and thresholds. The explicit-mask pathway is the
#' preferred validation reference because it does not hide classification rules.
#'
#' @param x Optional RGB image.
#' @param leaf_mask Optional binary leaf mask.
#' @param lesion_mask Optional binary lesion mask.
#' @param leaf_index Index used if `leaf_mask` is absent.
#' @param leaf_threshold Threshold used to obtain the leaf mask.
#' @param lesion_index Index used if `lesion_mask` is absent.
#' @param lesion_threshold Numeric threshold for lesion score. If `NULL`, Otsu is
#'   computed inside the leaf mask.
#' @param lesion_direction `"above"` or `"below"` the lesion threshold.
#' @return A `pheno_disease` list with masks and severity summary.
#' @export
#' @examples
#' d1 <- pheno_disease(
#'   leaf_mask = pheno_data("leaf_mask"),
#'   lesion_mask = pheno_data("lesion_mask")
#' )
#' d1$summary
#' img <- pheno_data("leaf_rgb")
#' d2 <- pheno_disease(img, lesion_index = "ExR", lesion_threshold = .15)
#' d2$summary
#' lm <- matrix(TRUE, 10, 10)
#' sm <- matrix(FALSE, 10, 10)
#' sm[1:2, ] <- TRUE
#' pheno_disease(leaf_mask = lm, lesion_mask = sm)$summary
pheno_disease <- function(x = NULL, leaf_mask = NULL, lesion_mask = NULL,
                          leaf_index = "ExG", leaf_threshold = "otsu",
                          lesion_index = "ExR", lesion_threshold = NULL,
                          lesion_direction = c("above","below")) {
  lesion_direction <- match.arg(lesion_direction)
  if (is.null(leaf_mask)) {
    if (is.null(x)) stop("Supply x or leaf_mask.", call.=FALSE)
    leaf_mask <- pheno_segment(x, leaf_index, leaf_threshold, direction="above")
  }
  leaf_mask <- as.matrix(leaf_mask)!=0; leaf_mask[is.na(leaf_mask)] <- FALSE
  if (is.null(lesion_mask)) {
    if (is.null(x)) stop("Supply x or lesion_mask.", call.=FALSE)
    score <- .pheno_index_matrix(x, lesion_index)
    vals <- score[leaf_mask & is.finite(score)]
    if (!length(vals)) stop("No finite lesion-index pixels inside leaf mask.", call.=FALSE)
    thr <- if (is.null(lesion_threshold)) .pheno_otsu(vals) else as.numeric(lesion_threshold)[1]
    lesion_mask <- if (lesion_direction=="above") score > thr else score < thr
    lesion_mask <- lesion_mask & leaf_mask
  } else {
    lesion_mask <- as.matrix(lesion_mask)!=0 & leaf_mask
    thr <- lesion_threshold
  }
  leaf_area <- sum(leaf_mask); lesion_area <- sum(lesion_mask)
  healthy_area <- leaf_area-lesion_area
  sev <- if (leaf_area>0) 100*lesion_area/leaf_area else NA_real_
  structure(list(
    summary=tibble::tibble(leaf_area_px=leaf_area, lesion_area_px=lesion_area,
                           healthy_area_px=healthy_area, severity_percent=sev),
    leaf_mask=leaf_mask, lesion_mask=lesion_mask,
    settings=list(leaf_index=leaf_index, lesion_index=lesion_index,
                  lesion_threshold=thr, lesion_direction=lesion_direction)
  ), class="pheno_disease")
}

#' @rdname pheno-print-core
#' @export
print.pheno_disease <- function(x, ...) { print(x$summary); invisible(x) }
