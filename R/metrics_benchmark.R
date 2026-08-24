# Segmentation metrics and benchmarking ----------------------------------

.pheno_binary_mask <- function(x, positive = NULL) {
  if (inherits(x, "pheno_prediction")) x <- x$mask %||% x$prediction
  if (is.logical(x)) return(as.matrix(x))
  x <- as.matrix(x)
  if (is.null(positive)) {
    u <- sort(unique(as.numeric(x[is.finite(x)])))
    if (all(u %in% c(0,1))) return(x != 0)
    positive <- max(u)
  }
  x == positive
}

.pheno_boundary <- function(mask) {
  m <- as.matrix(mask) != 0
  nr <- nrow(m); nc <- ncol(m)
  b <- matrix(FALSE, nr, nc)
  if (nr > 1) {
    b[-1,] <- b[-1,] | (m[-1,] != m[-nr,])
    b[-nr,] <- b[-nr,] | (m[-1,] != m[-nr,])
  }
  if (nc > 1) {
    b[,-1] <- b[,-1] | (m[,-1] != m[,-nc])
    b[,-nc] <- b[,-nc] | (m[,-1] != m[,-nc])
  }
  b
}

#' Binary segmentation metrics
#'
#' @param truth Ground-truth mask.
#' @param prediction Predicted mask or `pheno_prediction`.
#' @param positive Optional positive value for non-binary integer masks.
#' @return One-row tibble with confusion counts, IoU, Dice, precision, recall,
#'   specificity, F1, balanced accuracy, area bias, and a boundary disagreement
#'   fraction.
#' @export
#' @examples
#' truth <- matrix(c(1,1,0,0,1,1,0,0,0),3)
#' pred <- matrix(c(1,0,0,0,1,1,1,0,0),3)
#' pheno_segmentation_metrics(truth, pred)
#' pheno_segmentation_metrics(pheno_data("leaf_mask"), pheno_data("leaf_mask"))
#' p <- pheno_prediction(pred != 0); pheno_segmentation_metrics(truth, p)
pheno_segmentation_metrics <- function(truth, prediction, positive = NULL) {
  a <- .pheno_binary_mask(truth, positive)
  b <- .pheno_binary_mask(prediction, positive)
  if (!identical(dim(a), dim(b))) stop("truth and prediction masks must have identical dimensions.", call. = FALSE)
  ok <- !is.na(a) & !is.na(b); a <- a[ok]; b <- b[ok]
  tp <- sum(a & b); tn <- sum(!a & !b); fp <- sum(!a & b); fn <- sum(a & !b)
  div <- function(num, den) if (den == 0) NA_real_ else num / den
  precision <- div(tp, tp + fp); recall <- div(tp, tp + fn); specificity <- div(tn, tn + fp)
  iou <- div(tp, tp + fp + fn); dice <- div(2*tp, 2*tp + fp + fn)
  f1 <- if (is.na(precision) || is.na(recall) || precision + recall == 0) NA_real_ else 2*precision*recall/(precision+recall)
  bal <- mean(c(recall, specificity), na.rm = TRUE)
  area_bias <- mean(b) - mean(a)
  bt <- .pheno_boundary(.pheno_binary_mask(truth, positive))
  bp <- .pheno_boundary(.pheno_binary_mask(prediction, positive))
  boundary_disagreement <- mean(xor(bt, bp))
  tibble::tibble(tp=tp, tn=tn, fp=fp, fn=fn, iou=iou, dice=dice,
                 precision=precision, recall=recall, specificity=specificity,
                 f1=f1, balanced_accuracy=bal, area_bias=area_bias,
                 boundary_disagreement=boundary_disagreement)
}

#' Compare alternative segmentation methods
#'
#' @param truth Ground-truth binary mask.
#' @param ... Named predictions. Each may be a matrix or `pheno_prediction`.
#' @param phenotype_fun Optional function mapping a mask to a scalar phenotype.
#'   When supplied, phenotype bias relative to truth is included.
#' @return A tibble with one row per method.
#' @export
#' @examples
#' truth <- pheno_data("leaf_mask")
#' exg <- pheno_segment(pheno_data("leaf_rgb"), "ExG")
#' pheno_compare_segmentation(truth, exg = exg, perfect = truth)
#' pheno_compare_segmentation(truth, exg = exg, phenotype_fun = mean)
#' mock <- pheno_segment_dl(pheno_data("leaf_rgb"),
#'   function(z) matrix(as.numeric(truth), nrow(truth)))
#' pheno_compare_segmentation(truth, mock = mock, exg = exg)
pheno_compare_segmentation <- function(truth, ..., phenotype_fun = NULL) {
  preds <- list(...)
  if (!length(preds)) stop("Supply at least one prediction.", call. = FALSE)
  if (is.null(names(preds)) || any(!nzchar(names(preds)))) names(preds) <- paste0("method", seq_along(preds))
  truth_trait <- if (!is.null(phenotype_fun)) phenotype_fun(.pheno_binary_mask(truth)) else NULL
  rows <- lapply(seq_along(preds), function(i) {
    m <- pheno_segmentation_metrics(truth, preds[[i]])
    m$method <- names(preds)[i]
    if (!is.null(phenotype_fun)) {
      est <- phenotype_fun(.pheno_binary_mask(preds[[i]]))
      m$phenotype_estimate <- est
      m$phenotype_truth <- truth_trait
      m$phenotype_bias <- est - truth_trait
    }
    m
  })
  out <- do.call(rbind, rows)
  out[, c("method", setdiff(names(out), "method")), drop = FALSE]
}

#' Benchmark phenotyping methods
#'
#' Runs named functions repeatedly on the same input and records elapsed time,
#' output object size, a coarse process-memory delta, image dimensions, and
#' device metadata. Memory delta is not a peak-memory profiler and should be
#' interpreted only as a screening diagnostic.
#'
#' @param x Input image/object.
#' @param methods Named list of functions accepting `x`.
#' @param repetitions Number of repetitions per method.
#' @param device Informational device label or `"auto"`.
#' @param warmup Run each method once before timing.
#' @return A tibble with one row per timed repetition.
#' @export
#' @examples
#' img <- pheno_data("leaf_rgb")
#' b1 <- pheno_benchmark(img, list(exg = function(z) pheno_segment(z, "ExG")), repetitions = 1)
#' b2 <- pheno_benchmark(
#'   img, list(rgb = function(z) pheno_rgb_indices(z, c("ExG", "GLI"))),
#'   repetitions = 2
#' )
#' b3 <- pheno_benchmark(
#'   pheno_data("leaf_gray"), list(first = pheno_first_order),
#'   repetitions = 1, warmup = FALSE
#' )
pheno_benchmark <- function(x, methods, repetitions = 3L, device = "auto", warmup = TRUE) {
  if (!is.list(methods) || !length(methods) || !all(vapply(methods, is.function, logical(1)))) {
    stop("methods must be a non-empty named list of functions.", call. = FALSE)
  }
  if (is.null(names(methods)) || any(!nzchar(names(methods)))) names(methods) <- paste0("method", seq_along(methods))
  repetitions <- as.integer(repetitions)
  if (repetitions < 1L) stop("repetitions must be at least 1.", call. = FALSE)
  if (isTRUE(warmup)) invisible(lapply(methods, function(f) f(x)))
  dims <- dim(x); dimtxt <- if (is.null(dims)) as.character(length(x)) else paste(dims, collapse = "x")
  dev <- if (identical(device, "auto")) pheno_device("auto") else as.character(device)
  rows <- list()
  for (nm in names(methods)) for (r in seq_len(repetitions)) {
    gc_before <- sum(gc()[,2])
    t0 <- proc.time()[[3]]
    out <- methods[[nm]](x)
    elapsed <- proc.time()[[3]] - t0
    gc_after <- sum(gc()[,2])
    rows[[length(rows)+1L]] <- data.frame(
      method=nm, repetition=r, elapsed_sec=elapsed,
      output_mb=as.numeric(utils::object.size(out))/1024^2,
      memory_delta_mb=gc_after-gc_before, gpu_memory_mb=NA_real_,
      input_dimensions=dimtxt, device=dev, stringsAsFactors=FALSE
    )
  }
  tibble::as_tibble(do.call(rbind, rows))
}
