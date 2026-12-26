# Large-image tiling ------------------------------------------------------

#' Tile a large image with optional overlap
#'
#' @param x Numeric matrix or H x W x C array.
#' @param tile_size Tile height and width.
#' @param overlap Overlap in pixels, scalar or length two.
#' @param pad If `TRUE`, edge tiles are padded to `tile_size`; otherwise edge
#'   tiles may be smaller.
#' @param pad_value Value used for padding.
#' @return A `pheno_tiles` object containing tiles and their source coordinates.
#' @export
#' @examples
#' t1 <- pheno_tile(pheno_data("leaf_rgb"), tile_size = c(48,64), overlap = 8)
#' length(t1$tiles); head(t1$index)
#' t2 <- pheno_tile(pheno_data("leaf_gray"), tile_size = 32, overlap = 0, pad = FALSE)
#' t3 <- pheno_tile(pheno_data("canopy_rgb"), tile_size = c(50,50), overlap = c(10,10))
pheno_tile <- function(x, tile_size = c(256L, 256L), overlap = 32L, pad = TRUE, pad_value = 0) {
  if (!(is.matrix(x) || (is.array(x) && length(dim(x)) == 3L))) stop("x must be a matrix or H x W x C array.", call. = FALSE)
  if (length(tile_size) == 1L) tile_size <- rep(tile_size, 2L)
  if (length(overlap) == 1L) overlap <- rep(overlap, 2L)
  tile_size <- as.integer(tile_size); overlap <- as.integer(overlap)
  if (any(tile_size <= 0) || any(overlap < 0) || any(overlap >= tile_size)) stop("Require 0 <= overlap < tile_size.", call. = FALSE)
  nr <- dim(x)[1]; nc <- dim(x)[2]
  step <- tile_size - overlap
  starts <- function(n, size, by) {
    z <- seq.int(1L, max(1L, n - size + 1L), by = by)
    last <- max(1L, n - size + 1L)
    unique(c(z, last))
  }
  rs <- starts(nr, tile_size[1], step[1]); cs <- starts(nc, tile_size[2], step[2])
  tiles <- list(); rows <- list(); k <- 0L
  for (r0 in rs) for (c0 in cs) {
    k <- k + 1L
    r1 <- min(nr, r0 + tile_size[1] - 1L); c1 <- min(nc, c0 + tile_size[2] - 1L)
    if (is.matrix(x)) z <- x[r0:r1, c0:c1, drop = FALSE]
    else z <- x[r0:r1, c0:c1, , drop = FALSE]
    original_dim <- dim(z)
    if (isTRUE(pad) && (original_dim[1] != tile_size[1] || original_dim[2] != tile_size[2])) {
      if (is.matrix(x)) {
        zz <- matrix(pad_value, tile_size[1], tile_size[2]); zz[seq_len(original_dim[1]), seq_len(original_dim[2])] <- z
      } else {
        zz <- array(pad_value, c(tile_size, dim(x)[3])); zz[seq_len(original_dim[1]), seq_len(original_dim[2]), ] <- z
      }
      z <- zz
    }
    tiles[[k]] <- z
    rows[[k]] <- data.frame(tile = k, row_start = r0, row_end = r1, col_start = c0, col_end = c1,
                            valid_height = original_dim[1], valid_width = original_dim[2])
  }
  structure(list(tiles = tiles, index = tibble::as_tibble(do.call(rbind, rows)),
                 source_dim = dim(x), tile_size = tile_size, overlap = overlap,
                 padded = isTRUE(pad)), class = "pheno_tiles")
}

#' @rdname pheno-print-core
#' @export
print.pheno_tiles <- function(x, ...) {
  cat("<pheno_tiles>\n")
  cat("  source:", paste(x$source_dim, collapse = " x "), "\n")
  cat("  tiles:", length(x$tiles), " size:", paste(x$tile_size, collapse = " x "), " overlap:", paste(x$overlap, collapse = " x "), "\n")
  invisible(x)
}

#' Merge tiled numeric predictions
#'
#' Overlapping numeric predictions are averaged. Logical masks are converted to
#' numeric votes and thresholded at 0.5 when `logical_output = TRUE`.
#'
#' @param tiles A `pheno_tiles` object whose `tiles` elements contain numeric or
#'   logical predictions aligned to the original tile index.
#' @param logical_output Return a logical matrix after averaging.
#' @param threshold Threshold used for logical output.
#' @return Reconstructed matrix or array.
#' @export
#' @examples
#' img <- pheno_data("leaf_gray")
#' tt <- pheno_tile(img, 32, overlap = 8)
#' z <- pheno_merge_tiles(tt); dim(z)
#' mm <- pheno_tile(pheno_data("leaf_mask"), 32, overlap = 8)
#' all(pheno_merge_tiles(mm, logical_output = TRUE) == pheno_data("leaf_mask"))
#' rgb <- pheno_tile(pheno_data("leaf_rgb"), c(48,64), overlap = 8); dim(pheno_merge_tiles(rgb))
pheno_merge_tiles <- function(tiles, logical_output = FALSE, threshold = 0.5) {
  if (!inherits(tiles, "pheno_tiles")) stop("tiles must be a pheno_tiles object.", call. = FALSE)
  src <- tiles$source_dim
  ch <- if (length(dim(tiles$tiles[[1]])) == 3L) dim(tiles$tiles[[1]])[3] else 1L
  if (ch == 1L) { total <- matrix(0, src[1], src[2]); weight <- matrix(0, src[1], src[2]) }
  else { total <- array(0, c(src[1], src[2], ch)); weight <- array(0, c(src[1], src[2], ch)) }
  for (i in seq_along(tiles$tiles)) {
    ix <- tiles$index[i,]
    h <- ix$valid_height; w <- ix$valid_width
    z <- tiles$tiles[[i]]
    if (ch == 1L) {
      zz <- as.matrix(z)[seq_len(h), seq_len(w), drop = FALSE]
      total[ix$row_start:ix$row_end, ix$col_start:ix$col_end] <- total[ix$row_start:ix$row_end, ix$col_start:ix$col_end] + zz
      weight[ix$row_start:ix$row_end, ix$col_start:ix$col_end] <- weight[ix$row_start:ix$row_end, ix$col_start:ix$col_end] + 1
    } else {
      zz <- z[seq_len(h), seq_len(w), , drop = FALSE]
      total[ix$row_start:ix$row_end, ix$col_start:ix$col_end, ] <- total[ix$row_start:ix$row_end, ix$col_start:ix$col_end, ] + zz
      weight[ix$row_start:ix$row_end, ix$col_start:ix$col_end, ] <- weight[ix$row_start:ix$row_end, ix$col_start:ix$col_end, ] + 1
    }
  }
  out <- total / pmax(weight, 1)
  if (isTRUE(logical_output)) out <- out >= threshold
  out
}

#' Predict a large image tile-by-tile
#'
#' @param x Matrix/RGB array or a precomputed `pheno_tiles` object.
#' @param model Model accepted by `pheno_segment_dl()`.
#' @param tile_size Tile dimensions used when `x` is an image.
#' @param overlap Tile overlap.
#' @param classes Optional segmentation classes.
#' @param threshold Binary threshold after merging probabilities.
#' @param device Compute device.
#' @param ... Additional arguments passed to `pheno_segment_dl()`.
#' @return A `pheno_prediction` reconstructed from tile probabilities.
#' @export
#' @examples
#' img <- pheno_data("leaf_rgb")
#' mock <- function(z) matrix(.8, dim(z)[1], dim(z)[2])
#' p1 <- pheno_predict_tiles(img, mock, tile_size = c(48,64), overlap = 8)
#' mean(p1$mask)
#' p2 <- pheno_predict_tiles(pheno_tile(img, c(48,64), 8), mock)
#' dim(p2$probability)
pheno_predict_tiles <- function(x, model, tile_size = c(256L,256L), overlap = 32L,
                                classes = NULL, threshold = 0.5,
                                device = c("auto","cpu","cuda"), ...) {
  tt <- if (inherits(x, "pheno_tiles")) x else pheno_tile(x, tile_size, overlap, pad = TRUE)
  probs <- vector("list", length(tt$tiles)); runtimes <- numeric(length(tt$tiles))
  class_labels <- classes
  for (i in seq_along(tt$tiles)) {
    p <- pheno_segment_dl(tt$tiles[[i]], model, classes = class_labels, threshold = threshold,
                          device = match.arg(device), qc = FALSE, ...)
    if (is.null(class_labels)) class_labels <- p$classes
    probs[[i]] <- p$probability
    runtimes[i] <- p$runtime_sec %||% 0
  }
  pt <- tt; pt$tiles <- probs
  merged_prob <- pheno_merge_tiles(pt)
  k <- dim(merged_prob)[3]
  if (k == 2L) {
    mask <- merged_prob[,,2] >= threshold
    class(mask) <- c("pheno_mask","matrix","array")
  } else {
    mask <- apply(merged_prob, c(1,2), which.max)
    attr(mask, "class_labels") <- class_labels
  }
  pheno_prediction(mask, probability = merged_prob,
                   uncertainty = pheno_uncertainty(merged_prob),
                   classes = class_labels, threshold = if(k==2L) threshold else NULL,
                   engine = "tiled", device = match.arg(device),
                   runtime_sec = sum(runtimes),
                   provenance = list(task = "semantic_segmentation", tiled = TRUE,
                                     tile_size = tt$tile_size, overlap = tt$overlap))
}
