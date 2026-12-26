# Model registry ----------------------------------------------------------

.pheno_model_registry_env <- new.env(parent = emptyenv())

.pheno_model_required_fields <- c(
  "model_id", "task", "architecture", "classes", "input_size",
  "normalization", "training_dataset", "training_date", "engine",
  "engine_version", "weights_hash", "seed", "device", "loss",
  "optimizer", "augmentation", "validation_metrics", "license",
  "citation", "provenance"
)

.pheno_model_record <- function(model_id, task, architecture, classes = NULL,
                                input_size = NULL, normalization = NULL,
                                training_dataset = NULL, training_date = NULL,
                                engine = "native", engine_version = NULL,
                                weights_hash = NULL, seed = NULL, device = NULL,
                                loss = NULL, optimizer = NULL, augmentation = NULL,
                                validation_metrics = NULL, license = NULL,
                                citation = NULL, provenance = NULL,
                                weights_path = NULL, model = NULL) {
  stopifnot(is.character(model_id), length(model_id) == 1L, nzchar(model_id))
  structure(list(
    model_id = model_id,
    task = task,
    architecture = architecture,
    classes = classes,
    input_size = input_size,
    normalization = normalization,
    training_dataset = training_dataset,
    training_date = training_date,
    engine = engine,
    engine_version = engine_version,
    weights_hash = weights_hash,
    seed = seed,
    device = device,
    loss = loss,
    optimizer = optimizer,
    augmentation = augmentation,
    validation_metrics = validation_metrics,
    license = license,
    citation = citation,
    provenance = provenance,
    weights_path = weights_path,
    model = model
  ), class = "pheno_model_record")
}

#' Register a phenotyping model
#'
#' Adds a model record to OmniPhenoR's in-session registry. The registry stores
#' scientific provenance together with architecture and task metadata. A path to
#' model weights is hashed with SHA-256 when supplied. Registration does not
#' download software or weights.
#'
#' @param model_id Unique model identifier.
#' @param task Model task, for example `"semantic_segmentation"` or
#'   `"classification"`.
#' @param architecture Architecture label.
#' @param classes Character class labels.
#' @param input_size Expected input size, usually `c(height, width)`.
#' @param normalization Named normalization specification.
#' @param training_dataset Dataset name or provenance note.
#' @param training_date Training date or timestamp.
#' @param engine Execution engine, usually `"torch"` or `"native"`.
#' @param engine_version Engine version.
#' @param weights_path Optional existing weights file.
#' @param seed Training seed.
#' @param device Training device.
#' @param loss Loss description.
#' @param optimizer Optimizer description.
#' @param augmentation Augmentation specification.
#' @param validation_metrics Named metrics or table.
#' @param license Model/weights license.
#' @param citation Citation or persistent identifier.
#' @param provenance Additional named provenance list.
#' @param model Optional in-memory model object.
#' @param overwrite Replace an existing model identifier.
#' @return A `pheno_model_record` invisibly.
#' @export
#' @examples
#' pheno_model_register("leaf_demo", "semantic_segmentation", "unet_small",
#'   classes = c("background", "leaf"), seed = 123)
#' pheno_model_register("disease_demo", "classification", "cnn_small",
#'   classes = c("healthy", "diseased"), engine = "torch", overwrite = TRUE)
#' rec <- pheno_model_register("canopy_demo", "semantic_segmentation", "external",
#'   classes = c("soil", "vegetation"), provenance = list(study = "teaching"))
pheno_model_register <- function(model_id, task, architecture, classes = NULL,
                                 input_size = NULL, normalization = NULL,
                                 training_dataset = NULL, training_date = NULL,
                                 engine = "native", engine_version = NULL,
                                 weights_path = NULL, seed = NULL, device = NULL,
                                 loss = NULL, optimizer = NULL, augmentation = NULL,
                                 validation_metrics = NULL, license = NULL,
                                 citation = NULL, provenance = NULL, model = NULL,
                                 overwrite = FALSE) {
  if (exists(model_id, envir = .pheno_model_registry_env, inherits = FALSE) && !isTRUE(overwrite)) {
    stop("model_id already exists; use overwrite = TRUE to replace it.", call. = FALSE)
  }
  weights_hash <- NULL
  if (!is.null(weights_path)) {
    if (!file.exists(weights_path)) stop("weights_path does not exist.", call. = FALSE)
    weights_path <- normalizePath(weights_path, winslash = "/", mustWork = TRUE)
    weights_hash <- digest::digest(weights_path, file = TRUE, algo = "sha256")
  }
  if (is.null(engine_version) && .pheno_pkg_available(engine)) {
    engine_version <- as.character(utils::packageVersion(engine))
  }
  if (is.null(training_date)) training_date <- format(Sys.time(), tz = "UTC", usetz = TRUE)
  if (is.null(provenance)) provenance <- list()
  provenance$registered <- format(Sys.time(), tz = "UTC", usetz = TRUE)
  provenance$OmniPhenoR <- tryCatch(as.character(utils::packageVersion("OmniPhenoR")), error = function(e) "development")
  rec <- .pheno_model_record(
    model_id, task, architecture, classes, input_size, normalization,
    training_dataset, training_date, engine, engine_version, weights_hash,
    seed, device, loss, optimizer, augmentation, validation_metrics,
    license, citation, provenance, weights_path, model
  )
  assign(model_id, rec, envir = .pheno_model_registry_env)
  invisible(rec)
}

#' Inspect the phenotyping model registry
#'
#' @param task Optional regular expression filtering task names.
#' @return A tibble with one row per registered model.
#' @export
#' @examples
#' pheno_model_registry()
#' pheno_model_register("registry_example", "classification", "cnn_small")
#' pheno_model_registry("class")
#' pheno_model_registry("segment|class")
pheno_model_registry <- function(task = NULL) {
  ids <- ls(.pheno_model_registry_env, all.names = TRUE)
  if (!length(ids)) {
    return(tibble::tibble(
      model_id = character(), task = character(), architecture = character(),
      engine = character(), engine_version = character(), weights_hash = character()
    ))
  }
  rows <- lapply(ids, function(id) {
    z <- get(id, envir = .pheno_model_registry_env, inherits = FALSE)
    data.frame(
      model_id = z$model_id,
      task = as.character(z$task %||% NA_character_),
      architecture = as.character(z$architecture %||% NA_character_),
      engine = as.character(z$engine %||% NA_character_),
      engine_version = as.character(z$engine_version %||% NA_character_),
      weights_hash = as.character(z$weights_hash %||% NA_character_),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  if (!is.null(task)) out <- out[grepl(task, out$task, ignore.case = TRUE), , drop = FALSE]
  tibble::as_tibble(out)
}

#' Retrieve model metadata
#'
#' @param model_id Registered model identifier.
#' @return A `pheno_model_record`.
#' @export
#' @examples
#' pheno_model_register("info_example", "classification", "cnn_small", overwrite = TRUE)
#' pheno_model_info("info_example")
#' names(pheno_model_info("info_example"))
pheno_model_info <- function(model_id) {
  if (!exists(model_id, envir = .pheno_model_registry_env, inherits = FALSE)) {
    stop("Unknown model_id: ", model_id, call. = FALSE)
  }
  get(model_id, envir = .pheno_model_registry_env, inherits = FALSE)
}

#' Save a registered model record
#'
#' @param model Model identifier or `pheno_model_record`.
#' @param path Destination RDS path.
#' @param include_model Include the in-memory model object. Set `FALSE` for a
#'   lightweight metadata-only record.
#' @return Normalized output path invisibly.
#' @export
#' @examples
#' pheno_model_register("save_example", "classification", "cnn_small", overwrite = TRUE)
#' f <- tempfile(fileext = ".rds"); pheno_model_save("save_example", f)
#' pheno_model_load(f, register = FALSE)$model_id
#' unlink(f)
pheno_model_save <- function(model, path, include_model = TRUE) {
  rec <- if (is.character(model) && length(model) == 1L) pheno_model_info(model) else model
  if (!inherits(rec, "pheno_model_record")) stop("model must be a registered id or pheno_model_record.", call. = FALSE)
  if (!isTRUE(include_model)) rec$model <- NULL
  saveRDS(rec, path)
  invisible(normalizePath(path, winslash = "/", mustWork = TRUE))
}

#' Load a phenotyping model record
#'
#' @param path RDS file created by `pheno_model_save()`.
#' @param register Register the loaded record in the current session.
#' @param overwrite Replace an existing identifier when registering.
#' @return A `pheno_model_record`.
#' @export
#' @examples
#' pheno_model_register("load_example", "classification", "cnn_small", overwrite = TRUE)
#' f <- tempfile(fileext = ".rds"); pheno_model_save("load_example", f)
#' z <- pheno_model_load(f, register = FALSE); z$architecture
#' unlink(f)
pheno_model_load <- function(path, register = TRUE, overwrite = FALSE) {
  if (!file.exists(path)) stop("Model record file does not exist.", call. = FALSE)
  rec <- readRDS(path)
  if (!inherits(rec, "pheno_model_record")) stop("File is not a pheno_model_record.", call. = FALSE)
  if (isTRUE(register)) {
    if (exists(rec$model_id, envir = .pheno_model_registry_env, inherits = FALSE) && !isTRUE(overwrite)) {
      stop("model_id already exists; use overwrite = TRUE.", call. = FALSE)
    }
    assign(rec$model_id, rec, envir = .pheno_model_registry_env)
  }
  rec
}

#' @rdname pheno-print-core
#' @export
print.pheno_model_record <- function(x, ...) {
  cat("<pheno_model_record>", x$model_id, "\n")
  cat("  task:", x$task, "\n")
  cat("  architecture:", x$architecture, "\n")
  cat("  engine:", x$engine, if (!is.null(x$engine_version)) paste0(" ", x$engine_version) else "", "\n")
  cat("  classes:", if (length(x$classes)) paste(x$classes, collapse = ", ") else "not recorded", "\n")
  invisible(x)
}
