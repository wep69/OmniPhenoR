# Reference torch training ------------------------------------------------

.pheno_dataset_item <- function(ds, i) {
  img <- ds$images[[i]]
  if (is.character(img) && length(img) == 1L) img <- pheno_read(img)
  target <- if (is.null(ds$targets)) NULL else ds$targets[[i]]
  if (is.character(target) && length(target) == 1L && file.exists(target) && ds$task == "semantic_segmentation") {
    target <- pheno_read(target)
    if (is.array(target) && length(dim(target)) == 3L) target <- target[, , 1]
  }
  list(image = img, target = target)
}

.pheno_segmentation_target_tensor <- function(y, device, classes_n) {
  y <- as.matrix(y)
  if (is.logical(y)) lab <- ifelse(y, 2L, 1L)
  else {
    yy <- as.integer(y)
    u <- sort(unique(yy[is.finite(yy)]))
    if (length(u) > classes_n) stop("Segmentation target has more classes than the model output.", call. = FALSE)
    # Common 0..K-1 masks are shifted to R torch's class labels 1..K.
    if (length(u) && min(u) == 0L) yy <- yy + 1L
    lab <- yy
  }
  ten <- torch::torch_tensor(lab, dtype = torch::torch_long())$unsqueeze(1)
  if (device == "cuda") ten <- ten$cuda()
  ten
}

.pheno_class_target_tensor <- function(y, classes, device) {
  lab <- match(as.character(y), classes)
  if (is.na(lab)) stop("Classification target is not represented in classes.", call. = FALSE)
  ten <- torch::torch_tensor(as.integer(lab), dtype = torch::torch_long())
  if (device == "cuda") ten <- ten$cuda()
  ten
}

.pheno_eval_loss <- function(model, ds, indices, task, classes, device, loss_fn) {
  if (!length(indices)) return(NA_real_)
  model$eval()
  vals <- numeric(length(indices))
  for (j in seq_along(indices)) {
    z <- .pheno_dataset_item(ds, indices[j])
    input <- .pheno_to_chw_tensor(z$image, device)
    logits <- torch::with_no_grad(model(input))
    target <- if (task == "semantic_segmentation") {
      .pheno_segmentation_target_tensor(z$target, device, length(classes))
    } else .pheno_class_target_tensor(z$target, classes, device)
    vals[j] <- as.numeric(loss_fn(logits, target)$item())
  }
  mean(vals)
}

#' Train a compact R torch phenotyping model
#'
#' Provides a deliberately transparent reference trainer for small and medium
#' phenotyping studies. The function uses group-aware splitting, one image per
#' optimization step, explicit seeds, and recorded metadata. For large-scale
#' training, users can build custom torch data loaders while preserving the
#' model-record and prediction interfaces.
#'
#' @param data A `pheno_dl_dataset` with targets.
#' @param split Optional `pheno_split`. When omitted, `pheno_dl_split(data)` is
#'   used.
#' @param architecture `"unet_small"` for semantic segmentation or
#'   `"cnn_small"` for classification.
#' @param model Optional preconstructed torch module.
#' @param classes Optional class labels.
#' @param epochs Number of epochs.
#' @param learning_rate Adam learning rate.
#' @param base_channels Reference architecture width.
#' @param dropout Dropout probability.
#' @param augmentation Optional character operations or named arguments passed
#'   to `pheno_dl_augment()`; photometric augmentation must explicitly set
#'   `phenotype_preserving = FALSE`.
#' @param device `"auto"`, `"cpu"`, or `"cuda"`.
#' @param seed Reproducibility seed.
#' @param model_id Identifier for the trained fit.
#' @param register Register the fit and metadata in the session registry.
#' @param verbose Print epoch summaries.
#' @return A `pheno_model_fit` containing the torch model, learning history,
#'   split, classes, and provenance.
#' @export
#' @examples
#' if (OmniPhenoR:::.pheno_torch_runtime_ok()) {
#'   imgs <- replicate(4, pheno_data("leaf_rgb"), simplify = FALSE)
#'   masks <- replicate(4, pheno_data("leaf_mask"), simplify = FALSE)
#'   ds <- pheno_dl_dataset(imgs, masks, groups = paste0("plant", 1:4))
#'   sp <- pheno_dl_split(ds, proportions = c(.5,.25,.25), seed = 1)
#'   # A one-epoch example is intentionally not run during package checks.
#' }
#' # Model training (not run in checks; needs a working torch runtime
#' # and is time-consuming even for one epoch):
#' \dontrun{
#' fit <- pheno_train(ds, sp, epochs = 1, base_channels = 4, device = "cpu")
#' fit$history
#' }
pheno_train <- function(data, split = NULL,
                        architecture = c("unet_small", "cnn_small"), model = NULL,
                        classes = NULL, epochs = 10L, learning_rate = 1e-3,
                        base_channels = 16L, dropout = 0.1, augmentation = NULL,
                        device = c("auto", "cpu", "cuda"), seed = 123,
                        model_id = NULL, register = TRUE, verbose = interactive()) {
  .pheno_torch_required()
  if (!inherits(data, "pheno_dl_dataset")) stop("data must be a pheno_dl_dataset.", call. = FALSE)
  if (is.null(data$targets)) stop("Training data must include targets.", call. = FALSE)
  if (is.null(split)) split <- pheno_dl_split(data, seed = seed)
  if (!inherits(split, "pheno_split")) stop("split must be a pheno_split.", call. = FALSE)
  task <- data$task
  architecture <- match.arg(architecture)
  expected <- if (task == "semantic_segmentation") "unet_small" else "cnn_small"
  if (is.null(model) && architecture != expected) {
    stop("For task '", task, "', the built-in reference architecture is '", expected, "'.", call. = FALSE)
  }
  if (is.null(classes)) {
    if (task == "classification") classes <- sort(unique(as.character(unlist(data$targets))))
    else {
      vals <- unique(unlist(lapply(data$targets, function(z) unique(as.integer(z)))))
      vals <- vals[is.finite(vals)]
      k <- max(2L, length(unique(vals)))
      classes <- if (k == 2L) c("background", "foreground") else paste0("class", seq_len(k))
    }
  }
  if (length(classes) < 2L) stop("At least two classes are required.", call. = FALSE)
  first <- .pheno_dataset_item(data, split$train[1])$image
  in_channels <- if (is.matrix(first)) 1L else dim(first)[3]
  if (task == "semantic_segmentation" && (nrow(first) %% 4L != 0L || ncol(first) %% 4L != 0L)) {
    stop("unet_small requires image height and width divisible by 4; tile or resize before training.", call. = FALSE)
  }
  if (is.null(model)) {
    model <- if (task == "semantic_segmentation") pheno_unet(in_channels, length(classes), base_channels, dropout)
    else pheno_cnn(in_channels, length(classes), base_channels, dropout)
  }
  dev <- pheno_device(match.arg(device))
  if (dev == "cuda") model$cuda() else model$cpu()
  torch::torch_manual_seed(as.integer(seed))
  set.seed(seed)
  optimizer <- torch::optim_adam(model$parameters, lr = learning_rate)
  loss_fn <- torch::nn_cross_entropy_loss()
  epochs <- as.integer(epochs)
  if (epochs < 1L) stop("epochs must be at least 1.", call. = FALSE)
  history <- vector("list", epochs)
  for (ep in seq_len(epochs)) {
    model$train()
    order <- sample(split$train)
    losses <- numeric(length(order))
    for (j in seq_along(order)) {
      z <- .pheno_dataset_item(data, order[j])
      if (!is.null(augmentation)) {
        aug_args <- if (is.character(augmentation)) list(operations = augmentation) else augmentation
        if (!is.list(aug_args)) stop("augmentation must be NULL, character, or a named list.", call. = FALSE)
        if (!"seed" %in% names(aug_args)) aug_args$seed <- seed + ep * 10000L + j
        aug <- do.call(pheno_dl_augment, c(list(x = z$image, target = if(task == "semantic_segmentation") z$target else NULL), aug_args))
        z$image <- aug$image
        if (task == "semantic_segmentation") z$target <- aug$target
      }
      input <- .pheno_to_chw_tensor(z$image, dev)
      target <- if (task == "semantic_segmentation") .pheno_segmentation_target_tensor(z$target, dev, length(classes))
      else .pheno_class_target_tensor(z$target, classes, dev)
      optimizer$zero_grad()
      logits <- model(input)
      loss <- loss_fn(logits, target)
      loss$backward()
      optimizer$step()
      losses[j] <- as.numeric(loss$item())
    }
    val_loss <- .pheno_eval_loss(model, data, split$validation, task, classes, dev, loss_fn)
    history[[ep]] <- data.frame(epoch = ep, train_loss = mean(losses), validation_loss = val_loss)
    if (isTRUE(verbose)) message(sprintf("epoch %d: train=%.5f validation=%s", ep, mean(losses), ifelse(is.na(val_loss), "NA", sprintf("%.5f", val_loss))))
  }
  history <- tibble::as_tibble(do.call(rbind, history))
  if (is.null(model_id)) model_id <- paste0(task, "_", architecture, "_", format(Sys.time(), "%Y%m%d%H%M%S"))
  fit <- structure(list(
    model = model, model_id = model_id, task = task, architecture = architecture,
    classes = classes, split = split, history = history, engine = "torch",
    engine_version = as.character(utils::packageVersion("torch")), device = dev,
    seed = seed, loss = "cross_entropy", optimizer = "Adam",
    learning_rate = learning_rate, augmentation = augmentation,
    weights_hash = NULL,
    provenance = list(training_date = format(Sys.time(), tz = "UTC", usetz = TRUE),
                      R = R.version.string,
                      OmniPhenoR = tryCatch(as.character(utils::packageVersion("OmniPhenoR")), error=function(e) "development"))
  ), class = "pheno_model_fit")
  if (isTRUE(register)) {
    pheno_model_register(model_id, task, architecture, classes = classes,
      input_size = dim(first)[1:2], training_dataset = paste0(length(data$images), " images / ", length(unique(data$groups)), " groups"),
      engine = "torch", engine_version = fit$engine_version, seed = seed, device = dev,
      loss = fit$loss, optimizer = fit$optimizer, augmentation = augmentation,
      validation_metrics = utils::tail(history, 1), provenance = fit$provenance, model = model,
      overwrite = TRUE)
  }
  fit
}

#' @rdname pheno-print-core
#' @export
print.pheno_model_fit <- function(x, ...) {
  cat("<pheno_model_fit>", x$model_id, "\n")
  cat("  task:", x$task, " architecture:", x$architecture, "\n")
  cat("  classes:", paste(x$classes, collapse = ", "), "\n")
  cat("  epochs:", nrow(x$history), " device:", x$device, "\n")
  invisible(x)
}
