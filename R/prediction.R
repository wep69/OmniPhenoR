# Prediction objects and inference ----------------------------------------

#' Create a phenotyping prediction object
#'
#' @param prediction Predicted class, mask, or quantitative output.
#' @param probability Probability vector, matrix, or H x W x class array.
#' @param uncertainty Optional uncertainty result.
#' @param model_id Model identifier.
#' @param model_hash Optional model/weights SHA-256 hash.
#' @param classes Class labels.
#' @param threshold Decision threshold.
#' @param engine Inference engine.
#' @param device Compute device.
#' @param preprocessing Named preprocessing specification.
#' @param image_id Optional image identifier.
#' @param acquisition_id Optional acquisition identifier.
#' @param qc Optional quality-control result.
#' @param runtime_sec Optional inference runtime.
#' @param provenance Optional named provenance list.
#' @return A `pheno_prediction` object.
#' @export
#' @examples
#' p1 <- pheno_prediction(matrix(TRUE, 3, 3), probability = matrix(.9, 3, 3),
#'   model_id = "demo", classes = c("background", "leaf"), threshold = .5)
#' p2 <- pheno_prediction("healthy", probability = c(healthy = .8, diseased = .2),
#'   model_id = "classifier")
#' p3 <- pheno_prediction(c("leaf", "lesion"), engine = "native", provenance = list(seed = 1))
pheno_prediction <- function(prediction, probability = NULL, uncertainty = NULL,
                             model_id = NULL, model_hash = NULL, classes = NULL,
                             threshold = NULL, engine = "native", device = "cpu",
                             preprocessing = NULL, image_id = NULL, acquisition_id = NULL,
                             qc = NULL, runtime_sec = NULL, provenance = NULL) {
  if (is.null(provenance)) provenance <- list()
  provenance$created <- format(Sys.time(), tz = "UTC", usetz = TRUE)
  structure(list(
    prediction = prediction,
    mask = if (is.matrix(prediction) || is.array(prediction)) prediction else NULL,
    probability = probability,
    uncertainty = uncertainty,
    model_id = model_id,
    model_hash = model_hash,
    classes = classes,
    threshold = threshold,
    engine = engine,
    device = device,
    preprocessing = preprocessing,
    image_id = image_id,
    acquisition_id = acquisition_id,
    qc = qc,
    runtime_sec = runtime_sec,
    provenance = provenance
  ), class = "pheno_prediction")
}

#' @rdname pheno-print-core
#' @export
print.pheno_prediction <- function(x, ...) {
  cat("<pheno_prediction>\n")
  cat("  engine:", x$engine, " device:", x$device, "\n")
  if (!is.null(x$model_id)) cat("  model:", x$model_id, "\n")
  if (!is.null(x$classes)) cat("  classes:", paste(x$classes, collapse = ", "), "\n")
  if (!is.null(x$mask)) cat("  mask dimensions:", paste(dim(x$mask), collapse = " x "), "\n")
  if (!is.null(x$runtime_sec)) cat("  runtime:", signif(x$runtime_sec, 4), "s\n")
  invisible(x)
}

.pheno_resolve_model <- function(model) {
  if (is.character(model) && length(model) == 1L) return(pheno_model_info(model))
  if (inherits(model, "pheno_model_fit")) return(model)
  if (inherits(model, "pheno_model_record")) return(model)
  model
}

.pheno_extract_model_object <- function(model) {
  if (inherits(model, "pheno_model_fit")) return(model$model)
  if (inherits(model, "pheno_model_record")) return(model$model)
  model
}

.pheno_model_meta <- function(model, default_task = NULL) {
  if (inherits(model, "pheno_model_fit")) return(list(
    model_id = model$model_id, model_hash = model$weights_hash, classes = model$classes,
    task = model$task, engine = model$engine
  ))
  if (inherits(model, "pheno_model_record")) return(list(
    model_id = model$model_id, model_hash = model$weights_hash, classes = model$classes,
    task = model$task, engine = model$engine
  ))
  list(model_id = NULL, model_hash = NULL, classes = NULL, task = default_task,
       engine = if (is.function(model)) "function" else "torch")
}

.pheno_probability_from_function <- function(fun, x, task) {
  out <- fun(x)
  if (inherits(out, "pheno_prediction")) return(out$probability %||% out$prediction)
  if (!is.numeric(out) && !is.array(out) && !is.matrix(out)) {
    stop("Function models must return numeric probabilities/scores or pheno_prediction.", call. = FALSE)
  }
  out
}

.pheno_torch_segmentation_probability <- function(model, x, device) {
  .pheno_torch_required()
  object <- .pheno_extract_model_object(model)
  if (is.null(object)) stop("The model record does not contain an in-memory torch model.", call. = FALSE)
  object$eval()
  input <- .pheno_to_chw_tensor(x, device)
  t0 <- proc.time()[[3]]
  logits <- torch::with_no_grad(object(input))
  elapsed <- proc.time()[[3]] - t0
  d <- as.integer(logits$shape)
  if (length(d) != 4L) stop("Segmentation model must return N x C x H x W logits.", call. = FALSE)
  if (d[2] == 1L) {
    fg <- torch::torch_sigmoid(logits)
    arr <- as.array(fg$cpu())
    pfg <- matrix(as.numeric(arr), nrow = d[3], ncol = d[4])
    prob <- array(NA_real_, c(d[3], d[4], 2L))
    prob[, , 1] <- 1 - pfg
    prob[, , 2] <- pfg
  } else {
    pr <- torch::nnf_softmax(logits, dim = 2)
    arr <- as.array(pr$cpu())
    chw <- array(arr, dim = d[-1])
    prob <- aperm(chw, c(2, 3, 1))
  }
  list(probability = prob, runtime_sec = elapsed)
}

#' Neural semantic segmentation
#'
#' Runs semantic segmentation using either an in-memory/registered R `torch`
#' model or a user-supplied function that returns pixel probabilities. Function
#' models are useful for validation and for adapters to external engines.
#'
#' @param x RGB array or gray matrix.
#' @param model Torch model, `pheno_model_record`, `pheno_model_fit`, registered
#'   model id, or function.
#' @param classes Optional class labels. For a single-logit model, the default is
#'   `c("background", "foreground")`.
#' @param threshold Probability threshold for binary segmentation.
#' @param positive_class Positive class for binary segmentation.
#' @param device `"auto"`, `"cpu"`, or `"cuda"`.
#' @param image_id Optional image identifier.
#' @param qc Include `pheno_qc(x)` in the prediction object.
#' @return A `pheno_prediction` containing probabilities and mask.
#' @export
#' @examples
#' img <- pheno_data("leaf_rgb")
#' mock <- function(z) {
#'   s <- pheno_rgb_indices(z, "ExG")[, , 1]
#'   plogis(20 * (s - median(s)))
#' }
#' p1 <- pheno_segment_dl(img, mock); mean(p1$mask)
#' p2 <- pheno_segment_dl(img, mock, classes = c("background", "leaf"), threshold = .7)
#' if (OmniPhenoR:::.pheno_torch_runtime_ok()) {
#'   net <- pheno_unet(3, 2, base_channels = 4)
#'   p3 <- pheno_segment_dl(img, net, classes = c("background", "leaf"), device = "cpu")
#' }
pheno_segment_dl <- function(x, model, classes = NULL, threshold = 0.5,
                             positive_class = NULL, device = c("auto", "cpu", "cuda"),
                             image_id = NULL, qc = TRUE) {
  model <- .pheno_resolve_model(model)
  meta <- .pheno_model_meta(model, "semantic_segmentation")
  object <- .pheno_extract_model_object(model)
  device <- match.arg(device)
  if (is.function(object) && !inherits(object, "nn_module")) {
    dev <- "cpu"
    t0 <- proc.time()[[3]]
    raw <- .pheno_probability_from_function(object, x, "semantic_segmentation")
    runtime <- proc.time()[[3]] - t0
    if (is.matrix(raw)) {
      prob <- array(NA_real_, c(nrow(raw), ncol(raw), 2L))
      prob[, , 1] <- 1 - raw
      prob[, , 2] <- raw
    } else if (is.array(raw) && length(dim(raw)) == 3L) prob <- raw
    else stop("Segmentation function must return an H x W matrix or H x W x C array.", call. = FALSE)
    engine <- "function"
  } else {
    dev <- pheno_device(device)
    z <- .pheno_torch_segmentation_probability(model, x, dev)
    prob <- z$probability
    runtime <- z$runtime_sec
    engine <- "torch"
  }
  if (any(!is.finite(prob))) stop("Predicted probabilities contain non-finite values.", call. = FALSE)
  prob <- pmin(pmax(prob, 0), 1)
  k <- dim(prob)[3]
  classes <- classes %||% meta$classes
  if (is.null(classes)) classes <- if (k == 2L) c("background", "foreground") else paste0("class", seq_len(k))
  if (length(classes) != k) stop("classes must match the probability channel count.", call. = FALSE)
  dn <- dimnames(prob)
  if (is.null(dn)) dn <- vector("list", 3L)
  dn[[3]] <- classes
  dimnames(prob) <- dn
  if (k == 2L) {
    pos <- if (is.null(positive_class)) 2L else match(positive_class, classes)
    if (is.na(pos)) stop("positive_class was not found in classes.", call. = FALSE)
    mask <- prob[, , pos] >= threshold
    attr(mask, "positive_class") <- classes[pos]
    class(mask) <- c("pheno_mask", "matrix", "array")
    pred <- mask
  } else {
    mask <- apply(prob, c(1, 2), which.max)
    attr(mask, "class_labels") <- classes
    pred <- mask
  }
  unc <- pheno_uncertainty(prob, method = "entropy")
  pheno_prediction(prediction = pred, probability = prob, uncertainty = unc,
                   model_id = meta$model_id, model_hash = meta$model_hash,
                   classes = classes, threshold = if (k == 2L) threshold else NULL,
                   engine = engine, device = dev, image_id = image_id,
                   qc = if (isTRUE(qc)) pheno_qc(x) else NULL,
                   runtime_sec = runtime,
                   provenance = list(task = "semantic_segmentation"))
}

.pheno_torch_classification_probability <- function(model, x, device) {
  .pheno_torch_required()
  object <- .pheno_extract_model_object(model)
  if (is.null(object)) stop("The model record does not contain an in-memory torch model.", call. = FALSE)
  object$eval()
  input <- .pheno_to_chw_tensor(x, device)
  t0 <- proc.time()[[3]]
  logits <- torch::with_no_grad(object(input))
  elapsed <- proc.time()[[3]] - t0
  d <- as.integer(logits$shape)
  if (length(d) != 2L || d[1] != 1L) stop("Classification model must return N x C logits.", call. = FALSE)
  if (d[2] == 1L) {
    p <- as.numeric(as.array(torch::torch_sigmoid(logits)$cpu()))
    prob <- c(1 - p, p)
  } else {
    prob <- as.numeric(as.array(torch::nnf_softmax(logits, dim = 2)$cpu()))
  }
  list(probability = prob, runtime_sec = elapsed)
}

#' Neural image classification
#'
#' @param x RGB array or gray matrix.
#' @param model Torch model, registered record/fit, model id, or function.
#' @param classes Optional class labels.
#' @param device `"auto"`, `"cpu"`, or `"cuda"`.
#' @param image_id Optional image identifier.
#' @param qc Include image QC.
#' @return A `pheno_prediction`.
#' @export
#' @examples
#' img <- pheno_data("leaf_rgb")
#' fun <- function(z) c(healthy = .25, diseased = .75)
#' c1 <- pheno_classify_dl(img, fun); c1$prediction
#' c2 <- pheno_classify_dl(img, fun, classes = c("healthy", "diseased"), qc = FALSE)
#' # Runs only when the torch runtime (Lantern) works; otherwise skipped.
#' if (OmniPhenoR:::.pheno_torch_runtime_ok()) {
#'   net <- pheno_cnn(3, 2, base_channels = 4)
#'   c3 <- pheno_classify_dl(img, net, classes = c("healthy", "diseased"), device = "cpu")
#' }
pheno_classify_dl <- function(x, model, classes = NULL,
                              device = c("auto", "cpu", "cuda"), image_id = NULL,
                              qc = TRUE) {
  model <- .pheno_resolve_model(model)
  meta <- .pheno_model_meta(model, "classification")
  object <- .pheno_extract_model_object(model)
  device <- match.arg(device)
  if (is.function(object) && !inherits(object, "nn_module")) {
    dev <- "cpu"
    t0 <- proc.time()[[3]]
    raw_prob <- .pheno_probability_from_function(object, x, "classification")
    raw_names <- names(raw_prob)
    prob <- as.numeric(raw_prob)
    runtime <- proc.time()[[3]] - t0
    engine <- "function"
  } else {
    dev <- pheno_device(device)
    z <- .pheno_torch_classification_probability(model, x, dev)
    prob <- z$probability
    runtime <- z$runtime_sec
    engine <- "torch"
  }
  if (!length(prob) || any(!is.finite(prob))) stop("Classification probabilities are invalid.", call. = FALSE)
  if (any(prob < 0) || abs(sum(prob) - 1) > 1e-5) {
    ex <- exp(prob - max(prob)); prob <- ex / sum(ex)
  }
  classes <- classes %||% meta$classes %||% if (exists("raw_names", inherits = FALSE)) raw_names else NULL
  if (is.null(classes) || length(classes) != length(prob)) classes <- paste0("class", seq_along(prob))
  names(prob) <- classes
  pred <- classes[which.max(prob)]
  unc <- pheno_uncertainty(prob, method = "entropy")
  pheno_prediction(prediction = pred, probability = prob, uncertainty = unc,
                   model_id = meta$model_id, model_hash = meta$model_hash,
                   classes = classes, engine = engine, device = dev, image_id = image_id,
                   qc = if (isTRUE(qc)) pheno_qc(x) else NULL,
                   runtime_sec = runtime,
                   provenance = list(task = "classification"))
}

#' Unified model prediction
#'
#' @param x Image input.
#' @param model Model object, record, fit, id, or function.
#' @param task Optional task override.
#' @param ... Passed to `pheno_segment_dl()` or `pheno_classify_dl()`.
#' @return A `pheno_prediction`.
#' @export
#' @examples
#' img <- pheno_data("leaf_rgb")
#' pheno_predict(img, function(z) c(.3, .7), task = "classification")
#' pheno_predict(img, function(z) matrix(.8, dim(z)[1], dim(z)[2]), task = "semantic_segmentation")
#' rec <- pheno_model_register(
#'   "predict_demo", "classification", "function",
#'   model = function(z) c(.6, .4), overwrite = TRUE
#' )
#' pheno_predict(img, "predict_demo")
pheno_predict <- function(x, model, task = NULL, ...) {
  resolved <- .pheno_resolve_model(model)
  meta <- .pheno_model_meta(resolved)
  task <- task %||% meta$task
  if (is.null(task)) stop("task must be supplied when it cannot be inferred from the model.", call. = FALSE)
  if (task %in% c("semantic_segmentation", "segmentation")) return(pheno_segment_dl(x, resolved, ...))
  if (task %in% c("classification", "image_classification")) return(pheno_classify_dl(x, resolved, ...))
  stop("Unsupported prediction task: ", task, call. = FALSE)
}
