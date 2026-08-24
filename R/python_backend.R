# Optional Python capability layer ----------------------------------------

.pheno_python_requirements <- function() {
  list(
    plantcv = list(packages = "plantcv>=4.11,<5", python = ">=3.11,<3.14"),
    yolo = list(packages = "ultralytics>=8", python = ">=3.8"),
    ultralytics = list(packages = "ultralytics>=8", python = ">=3.8"),
    opencv = list(packages = "opencv-python>=4", python = ">=3.8"),
    generic = list(packages = character(), python = NULL)
  )
}

#' Inspect the optional Python environment
#'
#' The default does not initialize Python. This keeps package loading and CRAN
#' checks independent of Python. Set `initialize = TRUE` only when Python-backed
#' capabilities are deliberately being inspected or used.
#'
#' @param initialize Initialize Python through `reticulate`.
#' @param packages Python modules to inspect when initialization is allowed.
#' @return A tibble with Python and module availability information.
#' @export
#' @examples
#' pheno_python_status()
#' pheno_python_status(packages = c("plantcv", "ultralytics"))
#' if (requireNamespace("reticulate", quietly = TRUE)) pheno_python_status(FALSE)
pheno_python_status <- function(initialize = FALSE,
                                packages = c("plantcv", "ultralytics", "cv2", "torch")) {
  has_reticulate <- .pheno_pkg_available("reticulate")
  py_initialized <- FALSE
  py_available <- FALSE
  executable <- version <- NA_character_
  if (has_reticulate) {
    py_available <- isTRUE(tryCatch(reticulate::py_available(initialize = initialize), error = function(e) FALSE))
    if (isTRUE(initialize) && py_available) {
      cfg <- tryCatch(reticulate::py_config(), error = function(e) NULL)
      if (!is.null(cfg)) {
        py_initialized <- TRUE
        executable <- as.character(cfg$python %||% NA_character_)
        version <- as.character(cfg$version %||% NA_character_)
      }
    }
  }
  mod_available <- rep(NA, length(packages))
  mod_version <- rep(NA_character_, length(packages))
  if (has_reticulate && isTRUE(initialize) && py_available) {
    for (i in seq_along(packages)) {
      mod_available[i] <- isTRUE(tryCatch(reticulate::py_module_available(packages[i]), error = function(e) FALSE))
      if (isTRUE(mod_available[i])) {
        mod <- tryCatch(reticulate::import(packages[i], delay_load = FALSE), error = function(e) NULL)
        if (!is.null(mod)) mod_version[i] <- tryCatch(as.character(mod$`__version__`), error = function(e) NA_character_)
      }
    }
  }
  rows <- tibble::tibble(
    capability = c("reticulate", "python", packages),
    available = c(has_reticulate, if (has_reticulate) py_available else FALSE, mod_available),
    version = c(if (has_reticulate) as.character(utils::packageVersion("reticulate")) else NA_character_,
                version, mod_version),
    executable = c(NA_character_, executable, rep(executable, length(packages))),
    initialized = c(FALSE, py_initialized, rep(py_initialized, length(packages)))
  )
  rows
}

#' Inspect Python package/module availability
#'
#' @param packages Python module names.
#' @param initialize Allow Python initialization.
#' @return A filtered table from `pheno_python_status()`.
#' @export
#' @examples
#' pheno_python_packages(c("plantcv", "ultralytics"))
#' pheno_python_packages("cv2", initialize = FALSE)
#' pheno_python_packages(character())
pheno_python_packages <- function(packages = c("plantcv", "ultralytics", "cv2"), initialize = FALSE) {
  if (!length(packages)) return(tibble::tibble(capability=character(), available=logical(), version=character()))
  z <- pheno_python_status(initialize = initialize, packages = packages)
  z[z$capability %in% packages, , drop = FALSE]
}

#' Describe or explicitly declare Python requirements
#'
#' `action = "check"` is read-only. `action = "declare"` calls
#' `reticulate::py_require()` and therefore may cause reticulate to resolve an
#' environment later when Python is first initialized. Nothing is installed or
#' downloaded unless the user explicitly chooses `action = "declare"` and then
#' initializes Python.
#'
#' @param backend `plantcv`, `yolo`, `ultralytics`, `opencv`, or `generic`.
#' @param action `check` or explicit `declare`.
#' @param packages Optional package requirement override.
#' @param python_version Optional Python-version requirement override.
#' @return Requirement metadata invisibly for declaration, visibly for checks.
#' @export
#' @examples
#' pheno_python_require("plantcv")
#' pheno_python_require("yolo", action = "check")
#' if (FALSE) pheno_python_require("opencv", action = "declare")
pheno_python_require <- function(backend = c("plantcv", "yolo", "ultralytics", "opencv", "generic"),
                                 action = c("check", "declare"), packages = NULL,
                                 python_version = NULL) {
  backend <- match.arg(backend); action <- match.arg(action)
  req <- .pheno_python_requirements()[[backend]]
  packages <- packages %||% req$packages
  python_version <- python_version %||% req$python
  out <- list(backend=backend, packages=packages, python_version=python_version,
              reticulate_available=.pheno_pkg_available("reticulate"), action=action)
  if (action == "check") return(out)
  if (!.pheno_pkg_available("reticulate")) stop("reticulate is required to declare Python requirements.", call. = FALSE)
  if (!"py_require" %in% getNamespaceExports("reticulate")) {
    stop("This reticulate version does not export py_require(); update reticulate or manage Python explicitly.", call. = FALSE)
  }
  reticulate::py_require(packages = packages, python_version = python_version, action = "add")
  invisible(out)
}

#' Summarize the Python environment policy
#'
#' @param initialize Allow Python initialization.
#' @return A named list describing environment policy and status.
#' @export
#' @examples
#' pheno_python_environment()
#' pheno_python_environment(FALSE)$policy
#' names(pheno_python_environment())
pheno_python_environment <- function(initialize = FALSE) {
  list(
    policy = "optional; no Python initialization or installation during package load/check",
    status = pheno_python_status(initialize = initialize),
    requirements = .pheno_python_requirements(),
    managed_environment_guidance = "Use reticulate::py_require() explicitly when a managed environment is desired."
  )
}

#' Validate an optional Python backend without installing it
#'
#' @param backend Backend identifier.
#' @param initialize Allow Python initialization.
#' @return A one-row tibble.
#' @export
#' @examples
#' pheno_python_validate("plantcv")
#' pheno_python_validate("yolo", initialize = FALSE)
#' pheno_python_validate("opencv")
pheno_python_validate <- function(backend = c("plantcv", "yolo", "ultralytics", "opencv"), initialize = FALSE) {
  backend <- match.arg(backend)
  module <- switch(backend, plantcv="plantcv", yolo="ultralytics", ultralytics="ultralytics", opencv="cv2")
  z <- pheno_python_packages(module, initialize = initialize)
  tibble::tibble(backend=backend, module=module,
                 available=if(nrow(z)) z$available[1] else FALSE,
                 version=if(nrow(z)) z$version[1] else NA_character_,
                 initialized=isTRUE(initialize),
                 note=if(!isTRUE(initialize)) "Python not initialized; module status may be unknown." else "Validated by import availability only; scientific validation is separate.")
}

#' Write a reproducibility-oriented environment report
#'
#' @param path Optional Markdown output path.
#' @param initialize_python Allow Python initialization.
#' @return A named list invisibly when `path` is supplied, visibly otherwise.
#' @export
#' @examples
#' pheno_environment_report()
#' f <- tempfile(fileext = ".md"); pheno_environment_report(f); file.exists(f)
#' unlink(f)
pheno_environment_report <- function(path = NULL, initialize_python = FALSE) {
  out <- list(
    timestamp = format(Sys.time(), tz="UTC", usetz=TRUE),
    R = R.version.string,
    platform = R.version$platform,
    OmniPhenoR = tryCatch(as.character(utils::packageVersion("OmniPhenoR")), error=function(e) "development"),
    python = pheno_python_status(initialize = initialize_python),
    capabilities = pheno_capabilities()
  )
  if (is.null(path)) return(out)
  con <- file(path, open="wt", encoding="UTF-8"); on.exit(close(con), add=TRUE)
  writeLines(c("# OmniPhenoR environment report", "",
               paste0("- Generated: ", out$timestamp),
               paste0("- R: ", out$R),
               paste0("- Platform: ", out$platform),
               paste0("- OmniPhenoR: ", out$OmniPhenoR), "",
               "## Python status", "",
               paste(utils::capture.output(print(out$python)), collapse="\n"), "",
               "## Capability registry", "",
               paste(utils::capture.output(print(out$capabilities)), collapse="\n")), con)
  invisible(out)
}
