#' Segment plant tissue from an image
#'
#' Provides a unified segmentation entry point. Classical `"native"` execution
#' calculates an RGB index followed by Otsu or user-defined thresholding.
#' `engine = "torch"` delegates to `pheno_segment_dl()` and requires a model.
#' `engine = "auto"` selects torch only when a model is explicitly supplied;
#' otherwise it preserves the transparent native workflow. The chosen reason is
#' recorded as an attribute on native masks and in prediction provenance.
#'
#' @param x RGB image accepted by `pheno_rgb_indices()`, or a numeric matrix when
#'   `index = NULL`.
#' @param index RGB index name, usually `"ExG"`, `"GLI"`, or `"NGRDI"`.
#' @param threshold Numeric threshold or `"otsu"` for native segmentation. For
#'   torch segmentation, a numeric value is used as the binary probability
#'   threshold and `"otsu"` maps to 0.5.
#' @param direction `"above"`, `"below"`, or `"auto"` for native segmentation.
#' @param min_size Minimum connected-component size in pixels for native
#'   segmentation and optional post-processing of binary neural masks.
#' @param connectivity Four- or eight-neighbour connectivity.
#' @param invert Logical; invert the final native/binary mask.
#' @param engine `"native"`, `"auto"`, or `"torch"`.
#' @param model Optional model accepted by `pheno_segment_dl()`.
#' @param return `"mask"` for compatibility with 0.1.0 or `"prediction"` to
#'   retain probabilities, uncertainty, and model provenance.
#' @param ... Additional arguments passed to `pheno_segment_dl()` for torch
#'   execution.
#' @return A `pheno_mask`, or a `pheno_prediction` when
#'   `return = "prediction"`.
#' @export
#' @examples
#' img <- pheno_data("leaf_rgb"); m1 <- pheno_segment(img, "ExG"); mean(m1)
#' img2 <- pheno_data("canopy_rgb"); m2 <- pheno_segment(img2, "NGRDI", min_size = 30); sum(m2)
#' mock <- function(z) matrix(.8, dim(z)[1], dim(z)[2])
#' p <- pheno_segment(img, engine = "auto", model = mock, return = "prediction"); p$engine
pheno_segment <- function(x, index = "ExG", threshold = "otsu",
                          direction = c("auto","above","below"), min_size = 0L,
                          connectivity = c(8L,4L), invert = FALSE,
                          engine = c("native","auto","torch"), model = NULL,
                          return = c("mask","prediction"), ...) {
  engine <- match.arg(engine)
  return <- match.arg(return)
  if (engine == "auto") {
    engine_reason <- if (!is.null(model)) "model supplied, using model-based segmentation" else "no model supplied, using transparent native segmentation"
    engine <- if (!is.null(model)) "torch" else "native"
  } else engine_reason <- paste0("engine explicitly requested: ", engine)
  if (engine == "torch") {
    if (is.null(model)) stop("engine = 'torch' requires model.", call. = FALSE)
    thr <- if (is.character(threshold)) 0.5 else as.numeric(threshold)[1]
    pred <- pheno_segment_dl(x, model = model, threshold = thr, ...)
    pred$provenance$engine_reason <- engine_reason
    if (!is.null(pred$mask) && is.logical(pred$mask) && min_size > 1L) {
      lab <- .pheno_connected_components(pred$mask, as.integer(match.arg(as.character(connectivity), c("8","4"))))
      sizes <- tabulate(lab[lab > 0L]); keep <- which(sizes >= min_size)
      pred$mask <- matrix(lab %in% keep, nrow(lab), ncol(lab))
      class(pred$mask) <- c("pheno_mask","matrix","array")
      pred$prediction <- pred$mask
    }
    if (isTRUE(invert) && is.logical(pred$mask)) {
      pred$mask <- !pred$mask; pred$prediction <- pred$mask
    }
    return(if (return == "prediction") pred else pred$mask)
  }
  direction <- match.arg(direction)
  connectivity <- match.arg(as.character(connectivity), c("8","4"))
  connectivity <- as.integer(connectivity)
  if (is.null(index)) {
    if (!is.matrix(x) || !is.numeric(x)) stop("With index = NULL, x must be a numeric matrix.", call.=FALSE)
    score <- x
  } else score <- .pheno_index_matrix(x, index)
  thr <- if (is.character(threshold)) {
    if (!identical(tolower(threshold), "otsu")) stop("threshold must be numeric or 'otsu'.", call.=FALSE)
    .pheno_otsu(score)
  } else as.numeric(threshold)[1]
  if (!is.finite(thr)) stop("A finite threshold could not be determined.", call.=FALSE)
  if (direction == "auto") direction <- "above"
  mask <- if (direction == "above") score > thr else score < thr
  mask[is.na(mask)] <- FALSE
  if (min_size > 1L) {
    lab <- .pheno_connected_components(mask, connectivity)
    sizes <- tabulate(lab[lab > 0L]); keep <- which(sizes >= min_size)
    mask <- matrix(lab %in% keep, nrow = nrow(lab), ncol = ncol(lab))
  }
  if (isTRUE(invert)) mask <- !mask
  attr(mask,"threshold") <- thr
  attr(mask,"index") <- index
  attr(mask,"direction") <- direction
  attr(mask,"min_size") <- min_size
  attr(mask,"engine") <- "native"
  attr(mask,"engine_reason") <- engine_reason
  class(mask) <- c("pheno_mask","matrix","array")
  if (return == "prediction") {
    return(pheno_prediction(mask, probability = NULL, classes = c("background","foreground"),
                            threshold = thr, engine = "native", device = "cpu",
                            qc = pheno_qc(x), provenance = list(engine_reason = engine_reason,
                                                               index = index, direction = direction,
                                                               min_size = min_size)))
  }
  mask
}

#' @rdname pheno-print-core
#' @export
print.pheno_mask <- function(x, ...) {
  cat("<pheno_mask>", nrow(x), "x", ncol(x), "\n")
  cat("  foreground pixels:", sum(x, na.rm=TRUE), "(", round(100*mean(x, na.rm=TRUE),2), "%)\n")
  if (!is.null(attr(x,"index"))) cat("  index:", attr(x,"index"), " threshold:", signif(attr(x,"threshold"),5), "\n")
  if (!is.null(attr(x,"engine"))) cat("  engine:", attr(x,"engine"), "\n")
  invisible(x)
}
