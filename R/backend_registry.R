# External backend registry ------------------------------------------------

.pheno_backend_table <- function() {
  data.frame(
    backend_id = c("native", "torch", "plantcv", "ultralytics_yolo", "leafmachine2",
                   "maskrcnn_external", "python_function", "coco", "yolo_format"),
    language = c("R", "R/C++", "Python", "Python", "Python", "external", "R/Python", "format", "format"),
    package = c(NA, "torch", "plantcv", "ultralytics", "LeafMachine2", NA, "reticulate", "jsonlite", NA),
    task = c("classical phenotyping", "segmentation/classification", "plant image analysis",
             "detection/instance segmentation", "herbarium analysis", "instance segmentation",
             "custom adapter", "dataset interchange", "dataset interchange"),
    output_class = c("pheno_mask/pheno_prediction", "pheno_prediction", "pheno_prediction",
                     "pheno_detection/pheno_instances", "pheno_detection/data", "pheno_instances",
                     "canonical", "pheno_detection", "pheno_detection"),
    license = c("MIT (OmniPhenoR)", "BSD-style upstream R torch ecosystem", "MPL-2.0",
                "AGPL-3.0 or Ultralytics Enterprise", "GPL-3.0", "backend-specific",
                "adapter-specific", "format", "format"),
    status = c("recommended", "tested", "experimental", "experimental", "experimental",
               "experimental", "tested", "tested", "tested"),
    install_automatic = FALSE,
    stringsAsFactors = FALSE
  )
}

#' List registered analysis backends
#'
#' @param task Optional regular expression filtering task/backend text.
#' @return A tibble describing language, package, task, output, license, and status.
#' @export
#' @examples
#' pheno_backend_registry()
#' pheno_backend_registry("detection")
#' subset(pheno_backend_registry(), language == "Python")
pheno_backend_registry <- function(task = NULL) {
  x <- .pheno_backend_table()
  if (!is.null(task)) {
    keep <- grepl(task, paste(x$backend_id, x$task, x$output_class), ignore.case=TRUE)
    x <- x[keep, , drop=FALSE]
  }
  tibble::as_tibble(x)
}

#' Inspect one backend
#'
#' @param backend_id Backend identifier.
#' @return One-row tibble.
#' @export
#' @examples
#' pheno_backend_info("plantcv")
#' pheno_backend_info("ultralytics_yolo")
#' pheno_backend_info("native")
pheno_backend_info <- function(backend_id) {
  x <- .pheno_backend_table(); keep <- x$backend_id == backend_id
  if (!any(keep)) stop("Unknown backend_id: ", backend_id, call.=FALSE)
  tibble::as_tibble(x[keep, , drop=FALSE])
}

#' Validate backend availability without installing software
#'
#' @param backend_id Backend identifier.
#' @param initialize_python Allow Python initialization for Python backends.
#' @param path Optional external-backend path, especially LeafMachine2.
#' @return A one-row tibble.
#' @export
#' @examples
#' pheno_backend_validate("native")
#' pheno_backend_validate("plantcv", initialize_python = FALSE)
#' pheno_backend_validate("leafmachine2", path = tempdir())
pheno_backend_validate <- function(backend_id, initialize_python = FALSE, path = NULL) {
  info <- pheno_backend_info(backend_id)
  available <- FALSE; version <- NA_character_; note <- ""
  if (backend_id %in% c("native", "coco", "yolo_format", "python_function")) {
    available <- TRUE; note <- "Core adapter/format is available."
  } else if (backend_id == "torch") {
    available <- .pheno_pkg_available("torch")
    version <- if (available) as.character(utils::packageVersion("torch")) else NA_character_
  } else if (backend_id == "plantcv") {
    z <- pheno_python_validate("plantcv", initialize=initialize_python); available <- isTRUE(z$available[1]); version <- z$version[1]
  } else if (backend_id == "ultralytics_yolo") {
    z <- pheno_python_validate("yolo", initialize=initialize_python); available <- isTRUE(z$available[1]); version <- z$version[1]
    note <- "Ultralytics licensing must be reviewed for the intended use."
  } else if (backend_id == "leafmachine2") {
    z <- pheno_leafmachine_status(path=path); available <- isTRUE(z$available[1]); version <- z$version[1]; note <- z$note[1]
  } else if (backend_id == "maskrcnn_external") {
    available <- !is.null(path) && file.exists(path); note <- "External adapter/model path must be supplied and validated separately."
  }
  tibble::tibble(backend_id=backend_id, available=available, version=version,
                 status=info$status[1], license=info$license[1], note=note)
}
