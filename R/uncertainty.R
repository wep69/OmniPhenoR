# Probability uncertainty and calibration --------------------------------

#' Quantify predictive uncertainty
#'
#' Computes uncertainty from class probabilities. For segmentation arrays,
#' metrics are calculated pixel-wise. Entropy is normalized to 0--1 when more
#' than one class is present. Margin uncertainty is `1 - (p1 - p2)` for the two
#' largest class probabilities.
#'
#' @param probability Probability vector, matrix, or H x W x class array.
#' @param method `"entropy"`, `"margin"`, or `"confidence"`.
#' @param eps Numerical tolerance.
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
  p <- probability
  if (is.vector(p) && is.numeric(p)) {
    p <- pmax(as.numeric(p), 0); p <- p / sum(p)
    if (method == "entropy") return(.pheno_entropy(p) / log(max(2, length(p))))
    s <- sort(p, decreasing = TRUE)
    if (method == "margin") return(if (length(s) >= 2L) 1 - (s[1] - s[2]) else 0)
    return(1 - max(p))
  }
  if (is.matrix(p)) {
    # A single-class probability map: Bernoulli uncertainty.
    p <- pmin(pmax(p, eps), 1 - eps)
    if (method == "entropy") return(-(p * log(p) + (1-p)*log(1-p)) / log(2))
    if (method == "margin") return(1 - abs(2*p - 1))
    return(pmin(p, 1-p))
  }
  if (!is.array(p) || length(dim(p)) != 3L) stop("probability must be a vector, matrix, or H x W x C array.", call. = FALSE)
  d <- dim(p); k <- d[3]
  if (k < 2L) return(pheno_uncertainty(p[, , 1], method, eps))
  den <- apply(p, c(1,2), sum)
  den[den <= eps] <- 1
  for (j in seq_len(k)) p[, , j] <- p[, , j] / den
  out <- matrix(NA_real_, d[1], d[2])
  if (method == "entropy") {
    q <- pmax(p, eps)
    out <- -apply(q * log(q), c(1,2), sum) / log(k)
  } else if (method == "confidence") {
    out <- 1 - apply(p, c(1,2), max)
  } else {
    out <- apply(p, c(1,2), function(z) { s <- sort(z, decreasing = TRUE); 1 - (s[1] - s[2]) })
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
#' @param truth True class labels or integer class indices.
#' @param probability N x C probability matrix, or a vector of positive-class
#'   probabilities for binary outcomes.
#' @param classes Optional class labels matching probability columns.
#' @param bins Number of equal-width confidence bins.
#' @param eps Probability clipping tolerance.
#' @return A list with summary metrics and calibration table.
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
  if (is.vector(probability)) {
    p1 <- pmin(pmax(as.numeric(probability), eps), 1-eps)
    prob <- cbind(`0` = 1-p1, `1` = p1)
    if (is.null(classes)) classes <- c("0", "1")
  } else {
    prob <- as.matrix(probability)
    if (is.null(classes)) classes <- colnames(prob) %||% as.character(seq_len(ncol(prob)))
  }
  if (nrow(prob) != length(truth)) stop("truth and probability must have the same number of observations.", call. = FALSE)
  if (length(classes) != ncol(prob)) stop("classes must match probability columns.", call. = FALSE)
  rs <- rowSums(prob)
  if (any(!is.finite(rs)) || any(rs <= 0)) stop("Invalid probability rows.", call. = FALSE)
  prob <- prob / rs
  idx <- if (is.numeric(truth) && all(truth %in% seq_len(ncol(prob)))) as.integer(truth) else match(as.character(truth), as.character(classes))
  if (anyNA(idx)) stop("truth contains classes not represented in classes.", call. = FALSE)
  pred <- max.col(prob, ties.method = "first")
  conf <- prob[cbind(seq_len(nrow(prob)), pred)]
  correct <- as.numeric(pred == idx)
  onehot <- matrix(0, nrow(prob), ncol(prob)); onehot[cbind(seq_len(nrow(prob)), idx)] <- 1
  brier <- mean(rowSums((prob - onehot)^2))
  ptrue <- pmax(prob[cbind(seq_len(nrow(prob)), idx)], eps)
  logloss <- -mean(log(ptrue))
  br <- seq(0, 1, length.out = as.integer(bins) + 1L)
  bin <- cut(conf, breaks = br, include.lowest = TRUE, labels = FALSE)
  rows <- lapply(seq_len(as.integer(bins)), function(b) {
    ii <- which(bin == b)
    data.frame(bin = b, lower = br[b], upper = br[b+1], n = length(ii),
               mean_confidence = if(length(ii)) mean(conf[ii]) else NA_real_,
               accuracy = if(length(ii)) mean(correct[ii]) else NA_real_)
  })
  tab <- do.call(rbind, rows)
  use <- tab$n > 0
  ece <- sum((tab$n[use] / nrow(prob)) * abs(tab$accuracy[use] - tab$mean_confidence[use]))
  list(metrics = tibble::tibble(brier = brier, log_loss = logloss, ece = ece, accuracy = mean(correct)),
       calibration = tibble::as_tibble(tab), classes = classes)
}
