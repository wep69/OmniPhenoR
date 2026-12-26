# Probability uncertainty and calibration --------------------------------

# Validate probabilities without silent repair. Only deviations attributable
# to floating-point rounding (at most `tol`) are corrected, and that
# correction is declared in the documentation of the exported functions;
# anything larger (outside [0, 1], rows not summing to 1, NA/NaN/Inf) is an
# error, never clipped or renormalised away.
.pheno_prob_tol <- function(eps) {
  if (!is.numeric(eps) || length(eps) != 1L || !is.finite(eps) ||
      eps <= 0 || eps >= 0.5) {
    stop("eps must be a single finite number in (0, 0.5).", call. = FALSE)
  }
  # 1e-5 matches the tolerance already used for classification probabilities
  # elsewhere in the package; eps can only widen it.
  max(eps, 1e-5)
}

.pheno_check_prob_values <- function(p, tol, what = "probability") {
  if (!is.numeric(p) && !is.logical(p)) {
    stop(what, " must be numeric probabilities.", call. = FALSE)
  }
  p <- as.numeric(p)
  if (!length(p)) stop(what, " must not be empty.", call. = FALSE)
  if (any(!is.finite(p))) {
    stop(what, " must not contain NA, NaN, or infinite values.", call. = FALSE)
  }
  if (any(p < -tol) || any(p > 1 + tol)) {
    stop(what, " values must lie in [0, 1]; got range [",
         format(min(p)), ", ", format(max(p)),
         "]. Probabilities are not clipped silently.", call. = FALSE)
  }
  pmin(pmax(p, 0), 1)
}

.pheno_check_prob_sums <- function(sums, tol, what = "probability") {
  bad <- which(abs(sums - 1) > tol)
  if (length(bad)) {
    stop(what, " must sum to 1 over classes (tolerance ", format(tol),
         "); ", length(bad), " distribution(s) do not, e.g. sum = ",
         format(sums[bad[1]]),
         ". Probabilities are not renormalised silently.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Quantify predictive uncertainty
#'
#' Computes uncertainty from class probabilities. For segmentation arrays,
#' metrics are calculated pixel-wise. Entropy is normalized to 0--1 when more
#' than one class is present. Margin uncertainty is `1 - (p1 - p2)` for the two
#' largest class probabilities.
#'
#' Probabilities are validated, not repaired: values outside \[0, 1\],
#' `NA`/`NaN`/infinite values, and class distributions that do not sum to 1
#' are errors. The only correction applied is for floating-point rounding:
#' deviations of at most `max(eps, 1e-5)` are clipped/renormalised. A matrix
#' is a single-class (Bernoulli) probability map, so its entries must lie in
#' \[0, 1\] but need not sum to anything; a vector is one class distribution
#' and an `H x W x C` array holds one distribution per pixel, both of which
#' must sum to 1 over classes.
#'
#' @param probability Probability vector, matrix, or H x W x class array.
#' @param method `"entropy"`, `"margin"`, or `"confidence"`.
#' @param eps Numerical tolerance; see Details.
#' @return Numeric scalar or matrix, with summary attributes for image outputs.
#' @export
#' @references
#' Gal Y, Ghahramani Z (2016). Dropout as a Bayesian Approximation:
#' Representing Model Uncertainty in Deep Learning. *Proceedings of Machine
#' Learning Research* 48:1050-1059.
#' @examples
#' pheno_uncertainty(c(.8, .2), "entropy")
#' pheno_uncertainty(c(.55, .45), "margin")
#' p <- array(c(rep(.9, 16), rep(.1, 16)), c(4,4,2)); pheno_uncertainty(p, "confidence")
pheno_uncertainty <- function(probability, method = c("entropy", "margin", "confidence"), eps = 1e-12) {
  method <- match.arg(method)
  tol <- .pheno_prob_tol(eps)
  p <- probability
  if (is.vector(p) && (is.numeric(p) || is.logical(p))) {
    p <- .pheno_check_prob_values(p, tol)
    .pheno_check_prob_sums(sum(p), tol)
    p <- p / sum(p)
    if (method == "entropy") return(.pheno_entropy(p) / log(max(2, length(p))))
    s <- sort(p, decreasing = TRUE)
    if (method == "margin") return(if (length(s) >= 2L) 1 - (s[1] - s[2]) else 0)
    return(1 - max(p))
  }
  if (is.matrix(p)) {
    # A single-class probability map: Bernoulli uncertainty.
    vals <- .pheno_check_prob_values(p, tol)
    p <- matrix(vals, nrow = nrow(p), ncol = ncol(p), dimnames = dimnames(p))
    if (method == "entropy") {
      # 0 * log(0) is 0 by convention; no eps flooring inside the entropy.
      ent <- ifelse(p > 0, -p * log(p), 0) +
        ifelse(p < 1, -(1 - p) * log(1 - p), 0)
      return(ent / log(2))
    }
    if (method == "margin") return(1 - abs(2 * p - 1))
    return(pmin(p, 1 - p))
  }
  if (!is.array(p) || length(dim(p)) != 3L) stop("probability must be a vector, matrix, or H x W x C array.", call. = FALSE)
  d <- dim(p); k <- d[3]
  if (k < 1L) stop("probability array must have at least one class channel.", call. = FALSE)
  vals <- .pheno_check_prob_values(p, tol)
  p <- array(vals, dim = d, dimnames = dimnames(p))
  if (k < 2L) return(pheno_uncertainty(p[, , 1], method, eps))
  den <- apply(p, c(1, 2), sum)
  .pheno_check_prob_sums(as.numeric(den), tol,
                         "probability (per pixel)")
  for (j in seq_len(k)) p[, , j] <- p[, , j] / den
  out <- matrix(NA_real_, d[1], d[2])
  if (method == "entropy") {
    term <- ifelse(p > 0, p * log(p), 0)
    out <- -apply(term, c(1, 2), sum) / log(k)
  } else if (method == "confidence") {
    out <- 1 - apply(p, c(1, 2), max)
  } else {
    out <- apply(p, c(1, 2), function(z) { s <- sort(z, decreasing = TRUE); 1 - (s[1] - s[2]) })
  }
  attr(out, "summary") <- c(mean = mean(out, na.rm = TRUE), median = stats::median(out, na.rm = TRUE),
                             q95 = as.numeric(stats::quantile(out, .95, na.rm = TRUE)))
  out
}

#' Probability calibration diagnostics
#'
#' Computes Brier score, log loss, expected calibration error (ECE), and a
#' bin-level calibration table for binary or multiclass classification.
#'
#' The Brier score reported here is the **sum over classes**,
#' `mean_i sum_c (p_ic - y_ic)^2`, with range \[0, 2\]. For binary outcomes
#' supplied as a positive-class probability vector this is exactly twice the
#' conventional binary Brier score `mean((p - y)^2)` (range \[0, 1\]); divide
#' by two to compare with that convention. The definition is also returned in
#' `brier_definition`.
#'
#' Probabilities are validated, not repaired: values outside \[0, 1\],
#' `NA`/`NaN`/infinite values, and matrix rows that do not sum to 1 are
#' errors, apart from floating-point rounding deviations of at most
#' `max(eps, 1e-5)`. The single declared exception is log loss, where the
#' true-class probability is floored at `eps` so a confidently wrong
#' prediction yields a large finite loss instead of `Inf`.
#'
#' @param truth True class labels or integer class indices.
#' @param probability N x C probability matrix, or a vector of positive-class
#'   probabilities for binary outcomes.
#' @param classes Optional class labels matching probability columns.
#' @param bins Number of equal-width confidence bins.
#' @param eps Probability tolerance / log-loss floor; see Details.
#' @return A list with summary metrics, calibration table, classes, and the
#'   Brier-score definition.
#' @export
#' @references
#' Guo C, Pleiss G, Sun Y, Weinberger KQ (2017). On Calibration of Modern Neural
#' Networks. *Proceedings of Machine Learning Research* 70:1321-1330.
#' @examples
#' pheno_probability_calibration(c(0,1,1,0), c(.1,.8,.7,.2), bins = 2)
#' pr <- rbind(c(.8,.2), c(.3,.7), c(.4,.6), c(.9,.1))
#' pheno_probability_calibration(c("A","B","B","A"), pr, classes = c("A","B"))
#' pheno_probability_calibration(c(1,2,2,1), pr, bins = 4)$metrics
pheno_probability_calibration <- function(truth, probability, classes = NULL, bins = 10L, eps = 1e-12) {
  tol <- .pheno_prob_tol(eps)
  if (!is.numeric(bins) || length(bins) != 1L || !is.finite(bins) ||
      bins < 1 || bins != round(bins)) {
    stop("bins must be a single positive integer.", call. = FALSE)
  }
  bins <- as.integer(bins)
  if (!length(truth) || anyNA(truth)) {
    stop("truth must be non-empty and must not contain NA.", call. = FALSE)
  }
  binary_vector <- is.vector(probability) &&
    (is.numeric(probability) || is.logical(probability))
  if (is.logical(truth)) truth <- as.integer(truth)
  if (binary_vector) {
    p1 <- .pheno_check_prob_values(probability, tol)
    prob <- cbind(`0` = 1 - p1, `1` = p1)
    if (is.null(classes)) classes <- c("0", "1")
  } else if (is.matrix(probability) && (is.numeric(probability) || is.logical(probability))) {
    if (ncol(probability) < 2L) {
      stop("probability matrix must have at least two class columns; ",
           "supply a vector for binary positive-class probabilities.",
           call. = FALSE)
    }
    vals <- .pheno_check_prob_values(probability, tol)
    prob <- matrix(vals, nrow = nrow(probability), ncol = ncol(probability),
                   dimnames = dimnames(probability))
    .pheno_check_prob_sums(rowSums(prob), tol, "probability (per row)")
    prob <- prob / rowSums(prob)
    if (is.null(classes)) classes <- colnames(prob) %||% as.character(seq_len(ncol(prob)))
  } else {
    stop("probability must be a numeric vector or an N x C numeric matrix.",
         call. = FALSE)
  }
  if (nrow(prob) != length(truth)) stop("truth and probability must have the same number of observations.", call. = FALSE)
  if (length(classes) != ncol(prob)) stop("classes must match probability columns.", call. = FALSE)
  if (anyDuplicated(as.character(classes))) stop("classes must be unique.", call. = FALSE)
  # A binary probability vector is matched against the class labels (so an
  # all-ones truth is the positive class, not column index 1); a probability
  # matrix also accepts integer column indices.
  idx <- if (!binary_vector && is.numeric(truth) &&
             all(truth %in% seq_len(ncol(prob)))) as.integer(truth) else match(as.character(truth), as.character(classes))
  if (anyNA(idx)) stop("truth contains classes not represented in classes.", call. = FALSE)
  pred <- max.col(prob, ties.method = "first")
  conf <- prob[cbind(seq_len(nrow(prob)), pred)]
  correct <- as.numeric(pred == idx)
  onehot <- matrix(0, nrow(prob), ncol(prob)); onehot[cbind(seq_len(nrow(prob)), idx)] <- 1
  brier <- mean(rowSums((prob - onehot)^2))
  ptrue <- pmax(prob[cbind(seq_len(nrow(prob)), idx)], eps)
  logloss <- -mean(log(ptrue))
  br <- seq(0, 1, length.out = bins + 1L)
  bin <- cut(conf, breaks = br, include.lowest = TRUE, labels = FALSE)
  rows <- lapply(seq_len(bins), function(b) {
    ii <- which(bin == b)
    data.frame(bin = b, lower = br[b], upper = br[b + 1], n = length(ii),
               mean_confidence = if (length(ii)) mean(conf[ii]) else NA_real_,
               accuracy = if (length(ii)) mean(correct[ii]) else NA_real_)
  })
  tab <- do.call(rbind, rows)
  use <- tab$n > 0
  ece <- sum((tab$n[use] / nrow(prob)) * abs(tab$accuracy[use] - tab$mean_confidence[use]))
  list(metrics = tibble::tibble(brier = brier, log_loss = logloss, ece = ece, accuracy = mean(correct)),
       calibration = tibble::as_tibble(tab), classes = classes,
       brier_definition = paste0(
         "sum over classes: mean_i sum_c (p_ic - y_ic)^2, range [0, 2]; ",
         "for binary vector input this is twice mean((p - y)^2)"))
}
