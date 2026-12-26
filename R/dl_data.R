# Deep-learning data ------------------------------------------------------

#' Create a deep-learning dataset specification
#'
#' Stores image-level identity and optional biological grouping before any
#' train/validation/test split. Images can be arrays or file paths; targets can
#' be class labels, masks, or file paths. The object itself does not load data
#' into GPU memory.
#'
#' @param images List/vector of images or image paths.
#' @param targets Optional targets aligned with `images`.
#' @param ids Optional unique image identifiers.
#' @param groups Optional biological/experimental grouping variable such as
#'   plant, plot, genotype, environment, or acquisition session.
#' @param task `"semantic_segmentation"` or `"classification"`.
#' @param metadata Optional data frame with one row per image.
#' @return A `pheno_dl_dataset` object.
#' @export
#' @examples
#' imgs <- list(pheno_data("leaf_rgb"), pheno_data("leaf_rgb"))
#' ds1 <- pheno_dl_dataset(imgs, targets = c("healthy", "diseased"), task = "classification")
#' ds1
#' ds2 <- pheno_dl_dataset(imgs, targets = list(pheno_data("leaf_mask"), pheno_data("leaf_mask")),
#'   groups = c("plant1", "plant2"), task = "semantic_segmentation")
#' ds3 <- pheno_dl_dataset(imgs, ids = c("a", "b"), groups = c("plot1", "plot1"),
#'   metadata = data.frame(treatment = c("control", "stress")))
pheno_dl_dataset <- function(images, targets = NULL, ids = NULL, groups = NULL,
                             task = c("semantic_segmentation", "classification"),
                             metadata = NULL) {
  task <- match.arg(task)
  if (!is.list(images)) images <- as.list(images)
  n <- length(images)
  if (!n) stop("images must contain at least one item.", call. = FALSE)
  if (is.null(ids)) ids <- sprintf("image_%05d", seq_len(n))
  if (length(ids) != n || anyDuplicated(ids)) stop("ids must be unique and aligned with images.", call. = FALSE)
  if (is.null(groups)) groups <- ids
  if (length(groups) != n) stop("groups must be aligned with images.", call. = FALSE)
  if (!is.null(targets) && length(targets) != n) stop("targets must be aligned with images.", call. = FALSE)
  if (is.null(metadata)) metadata <- data.frame(row.names = seq_len(n))
  if (nrow(metadata) != n) stop("metadata must have one row per image.", call. = FALSE)
  structure(list(
    images = images,
    targets = targets,
    ids = as.character(ids),
    groups = as.character(groups),
    task = task,
    metadata = metadata,
    provenance = list(created = format(Sys.time(), tz = "UTC", usetz = TRUE))
  ), class = "pheno_dl_dataset")
}

#' @rdname pheno-print-core
#' @export
print.pheno_dl_dataset <- function(x, ...) {
  cat("<pheno_dl_dataset>\n")
  cat("  task:", x$task, "\n")
  cat("  images:", length(x$images), "\n")
  cat("  groups:", length(unique(x$groups)), "\n")
  cat("  targets:", if (is.null(x$targets)) "no" else "yes", "\n")
  invisible(x)
}

#' Group-aware train/validation/test splitting
#'
#' Splits complete biological groups rather than individual pixels or repeated
#' images. This is designed to reduce leakage when several images originate
#' from the same plant, plot, genotype, environment, or acquisition unit.
#'
#' @param x `pheno_dl_dataset`, data frame, or integer sample count.
#' @param group Optional group vector or column name. For a `pheno_dl_dataset`,
#'   its stored `groups` are used by default.
#' @param proportions Train, validation, and test proportions. Names are
#'   recommended.
#' @param seed Random seed used to shuffle groups.
#' @param stratify Optional group-level stratification vector. A vector aligned
#'   with observations is reduced to the first value in each group.
#' @return A `pheno_split` list containing row indices and group assignments.
#' @export
#' @references
#' Kapoor S, Narayanan A (2023). Leakage and the reproducibility crisis in
#' machine-learning-based science. *Patterns* 4(9):100804.
#' \doi{10.1016/j.patter.2023.100804}.
#' @examples
#' ds <- pheno_dl_dataset(as.list(1:12), targets = rep(c("A", "B"), 6),
#'   groups = rep(paste0("plant", 1:6), each = 2), task = "classification")
#' s1 <- pheno_dl_split(ds, seed = 7); lengths(s1[c("train", "validation", "test")])
#' s2 <- pheno_dl_split(12, group = rep(1:6, each = 2), proportions = c(.5, .25, .25), seed = 9)
#' s3 <- pheno_dl_split(data.frame(plot = rep(LETTERS[1:6], each = 2)), group = "plot", seed = 11)
pheno_dl_split <- function(x, group = NULL, proportions = c(train = 0.70, validation = 0.15, test = 0.15),
                           seed = 123, stratify = NULL) {
  if (inherits(x, "pheno_dl_dataset")) {
    n <- length(x$images)
    g <- if (is.null(group)) x$groups else group
  } else if (is.data.frame(x)) {
    n <- nrow(x)
    if (is.character(group) && length(group) == 1L) {
      if (!group %in% names(x)) stop("group column not found.", call. = FALSE)
      g <- x[[group]]
    } else g <- group
  } else if (length(x) == 1L && is.numeric(x)) {
    n <- as.integer(x)
    g <- group
  } else {
    n <- length(x)
    g <- group
  }
  if (is.null(g)) g <- seq_len(n)
  if (length(g) != n) stop("group must be aligned with observations.", call. = FALSE)
  if (anyNA(g)) stop("group cannot contain missing values.", call. = FALSE)
  p <- as.numeric(proportions)
  if (length(p) != 3L || any(!is.finite(p)) || any(p < 0) || sum(p) <= 0) {
    stop("proportions must contain three non-negative finite values.", call. = FALSE)
  }
  p <- p / sum(p)
  nm <- names(proportions)
  if (is.null(nm) || !all(c("train", "validation", "test") %in% nm)) nm <- c("train", "validation", "test")
  names(p) <- nm
  p <- p[c("train", "validation", "test")]
  groups <- unique(as.character(g))
  set.seed(seed)
  if (is.null(stratify)) {
    ordered <- sample(groups)
  } else {
    if (length(stratify) != n) stop("stratify must align with observations.", call. = FALSE)
    tmp <- split(as.character(stratify), as.character(g))
    strata <- vapply(tmp, function(z) { ii <- which(!is.na(z)); if (!length(ii)) "__NA__" else z[ii[1]] }, character(1))
    ordered <- unlist(lapply(split(names(strata), strata), sample), use.names = FALSE)
  }
  counts <- table(factor(as.character(g), levels = ordered))
  targets <- p * n
  allocation <- stats::setNames(vector("list", 3L), c("train", "validation", "test"))
  load <- stats::setNames(c(0, 0, 0), names(allocation))
  for (gr in ordered) {
    size <- as.numeric(counts[[gr]])
    deficit <- targets - load
    # Prefer the split furthest below its target; ties follow train/validation/test.
    j <- which.max(deficit)
    allocation[[j]] <- c(allocation[[j]], gr)
    load[j] <- load[j] + size
  }
  idx <- lapply(allocation, function(gs) which(as.character(g) %in% gs))
  structure(c(idx, list(
    groups = allocation,
    proportions = p,
    seed = seed,
    split_by_group = TRUE
  )), class = "pheno_split")
}

#' @rdname pheno-print-core
#' @export
print.pheno_split <- function(x, ...) {
  cat("<pheno_split> group-aware\n")
  cat("  train:", length(x$train), "rows;", length(x$groups$train), "groups\n")
  cat("  validation:", length(x$validation), "rows;", length(x$groups$validation), "groups\n")
  cat("  test:", length(x$test), "rows;", length(x$groups$test), "groups\n")
  invisible(x)
}

.pheno_blur3 <- function(a) {
  if (is.matrix(a)) return(.pheno_convolve2d(a, matrix(1 / 9, 3, 3)))
  out <- a
  for (k in seq_len(dim(a)[3])) out[, , k] <- .pheno_convolve2d(a[, , k], matrix(1 / 9, 3, 3))
  out
}

#' Apply auditable image augmentation
#'
#' Applies selected geometric and photometric transformations while returning a
#' transformation log. Geometric operations are synchronised with an optional
#' segmentation target. Strong colour changes can alter biological colour
#' phenotypes, so `phenotype_preserving = TRUE` rejects colour augmentation.
#'
#' @param x RGB image array or numeric matrix.
#' @param target Optional segmentation target matrix.
#' @param operations Character vector among `flip_h`, `flip_v`, `rotate90`,
#'   `brightness`, `contrast`, `gamma`, `noise`, and `blur`.
#' @param probability Per-operation application probability.
#' @param seed Random seed.
#' @param brightness Multiplicative brightness range.
#' @param contrast Multiplicative contrast range.
#' @param gamma Gamma range.
#' @param noise_sd Maximum Gaussian noise standard deviation on unit scale.
#' @param phenotype_preserving If `TRUE`, reject photometric augmentation that
#'   can change a colour-derived phenotype.
#' @return A list with augmented image, target, log, and seed.
#' @export
#' @references
#' Shorten C, Khoshgoftaar TM (2019). A survey on Image Data Augmentation for
#' Deep Learning. *Journal of Big Data* 6:60.
#' \doi{10.1186/s40537-019-0197-0}.
#' @examples
#' a1 <- pheno_dl_augment(pheno_data("leaf_rgb"), pheno_data("leaf_mask"),
#'   operations = c("flip_h", "rotate90"), probability = 1, seed = 1)
#' dim(a1$image); dim(a1$target)
#' a2 <- pheno_dl_augment(pheno_data("leaf_rgb"), operations = "noise", probability = 1,
#'   seed = 2, phenotype_preserving = FALSE)
#' a3 <- pheno_dl_augment(pheno_data("leaf_gray"), operations = "blur", probability = 1,
#'   seed = 3, phenotype_preserving = FALSE)
pheno_dl_augment <- function(x, target = NULL,
                             operations = c("flip_h", "flip_v", "rotate90"),
                             probability = 0.5, seed = 123,
                             brightness = c(0.9, 1.1), contrast = c(0.9, 1.1),
                             gamma = c(0.9, 1.1), noise_sd = 0.02,
                             phenotype_preserving = TRUE) {
  allowed <- c("flip_h", "flip_v", "rotate90", "brightness", "contrast", "gamma", "noise", "blur")
  bad <- setdiff(operations, allowed)
  if (length(bad)) stop("Unknown augmentation operation: ", paste(bad, collapse = ", "), call. = FALSE)
  photometric <- c("brightness", "contrast", "gamma", "noise", "blur")
  if (isTRUE(phenotype_preserving) && any(operations %in% photometric)) {
    stop("Photometric augmentation may alter colour phenotypes; set phenotype_preserving = FALSE explicitly.", call. = FALSE)
  }
  if (length(probability) == 1L) probability <- rep(probability, length(operations))
  if (length(probability) != length(operations) || any(probability < 0 | probability > 1)) {
    stop("probability must be length 1 or match operations, with values in [0,1].", call. = FALSE)
  }
  img <- x
  tar <- target
  log <- list()
  set.seed(seed)
  flip_h <- function(z) {
    if (is.matrix(z)) z[, ncol(z):1, drop = FALSE] else z[, dim(z)[2]:1, , drop = FALSE]
  }
  flip_v <- function(z) {
    if (is.matrix(z)) z[nrow(z):1, , drop = FALSE] else z[dim(z)[1]:1, , , drop = FALSE]
  }
  rot90 <- function(z, k = 1L) {
    for (i in seq_len(k %% 4L)) {
      if (is.matrix(z)) z <- t(z[nrow(z):1, , drop = FALSE])
      else {
        out <- array(NA_real_, c(dim(z)[2], dim(z)[1], dim(z)[3]))
        for (cc in seq_len(dim(z)[3])) out[, , cc] <- t(z[dim(z)[1]:1, , cc, drop = TRUE])
        z <- out
      }
    }
    z
  }
  for (i in seq_along(operations)) {
    op <- operations[i]
    applied <- stats::runif(1) <= probability[i]
    detail <- NULL
    if (applied) {
      if (op == "flip_h") { img <- flip_h(img); if (!is.null(tar)) tar <- flip_h(tar) }
      if (op == "flip_v") { img <- flip_v(img); if (!is.null(tar)) tar <- flip_v(tar) }
      if (op == "rotate90") {
        k <- sample(1:3, 1); img <- rot90(img, k); if (!is.null(tar)) tar <- rot90(tar, k); detail <- paste0(k * 90, " degrees")
      }
      if (op == "brightness") { f <- stats::runif(1, min(brightness), max(brightness)); img <- img * f; detail <- f }
      if (op == "contrast") { f <- stats::runif(1, min(contrast), max(contrast)); m <- mean(img, na.rm = TRUE); img <- (img - m) * f + m; detail <- f }
      if (op == "gamma") { f <- stats::runif(1, min(gamma), max(gamma)); img <- pmax(img, 0)^f; detail <- f }
      if (op == "noise") { s <- stats::runif(1, 0, noise_sd); img <- img + stats::rnorm(length(img), 0, s); dim(img) <- dim(x); detail <- s }
      if (op == "blur") img <- .pheno_blur3(img)
    }
    log[[length(log) + 1L]] <- data.frame(operation = op, applied = applied, detail = I(list(detail)))
  }
  if (is.numeric(img) && all(is.finite(range(x, na.rm = TRUE))) && min(x, na.rm = TRUE) >= 0 && max(x, na.rm = TRUE) <= 1.0001) {
    img <- pmin(pmax(img, 0), 1)
  }
  structure(list(image = img, target = tar, log = do.call(rbind, log), seed = seed,
                 phenotype_preserving = phenotype_preserving), class = "pheno_augmentation")
}
