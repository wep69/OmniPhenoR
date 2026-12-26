#' Plot common phenotyping objects
#'
#' Convenience wrapper around the `autoplot()` methods: RGB images, masks,
#' one RGB index layer, and every stored texture method. Figures use the
#' package theme and colourblind-safe palette, carry titles/captions
#' declaring missing values, and large rasters are downsampled for display
#' with a warning (the stored object is unchanged).
#'
#' @param x Input image or result object.
#' @param type Plot type: `"image"`, `"mask"`, `"index"`, or `"texture"`.
#' @param index RGB index when `type = "index"`. Passing a texture method
#'   positionally here is an error, not a silent default.
#' @param texture_method Texture result name when `type = "texture"`.
#' @param image Optional RGB array drawn under a mask.
#' @return A ggplot object.
#' @export
#' @examples
#' pheno_plot(pheno_data("leaf_rgb"), "image")
#' pheno_plot(pheno_segment(pheno_data("leaf_rgb")), "mask")
#' pheno_plot(pheno_data("leaf_rgb"), "index", index = "ExG")
#' pheno_plot(pheno_texture(pheno_data("leaf_gray"), "lbp"),
#'            "texture", texture_method = "lbp")
pheno_plot <- function(x, type = c("image", "mask", "index", "texture"),
                       index = "ExG", texture_method = "gabor",
                       image = NULL) {
  type <- match.arg(type)
  texture_methods <- c("first_order", "lbp", "hog", "laws", "glrlm",
                       "glcm", "gabor", "dwt", "fft")
  if (type == "texture" && !missing(index) && missing(texture_method)) {
    if (index %in% texture_methods)
      stop(sprintf(paste0("OmniPhenoR: '%s' was passed positionally to `index`, ",
                          "but type = \"texture\" needs texture_method = \"%s\". ",
                          "Refusing to plot a different method silently."),
                   index, index), call. = FALSE)
    stop("OmniPhenoR: `index` is only used with type = \"index\"; ",
         "for texture use texture_method=.", call. = FALSE)
  }
  if (type != "index" && type != "texture" && !missing(index))
    stop("OmniPhenoR: `index` is only used with type = \"index\".", call. = FALSE)
  if (type != "texture" && !missing(texture_method))
    stop("OmniPhenoR: `texture_method` is only used with type = \"texture\".",
         call. = FALSE)
  if (type == "image") return(.pres_plot_image(x))
  if (type == "mask") {
    if (inherits(x, "pheno_mask")) return(ggplot2::autoplot(x, image = image))
    m <- as.matrix(x)
    cat_mat <- matrix(ifelse(is.na(m), NA_character_,
                             ifelse(m != 0, "foreground", "background")),
                      nrow(m), ncol(m))
    return(.pres_cat_raster(
      cat_mat, c("background", "foreground"), c("#D9D9D9", "#009E73"),
      "Mask", "plain matrix input; segmentation parameters not recorded",
      paste(.pres_fg_sentence(m),
            "Non-binary values are shown as foreground."),
      "Binary mask from a plain matrix.", image = image, legend = "mask"))
  }
  if (type == "index") {
    m <- .pheno_index_matrix(x, index)
    return(.pres_cont_raster(
      as.matrix(m), sprintf("RGB index: %s", index),
      "diverging scale centred at 0",
      if (any(is.finite(m)))
        sprintf("%s range [%.3f, %.3f] over finite pixels.",
                index, min(m[is.finite(m)]), max(m[is.finite(m)]))
      else sprintf("%s has no finite pixels (all missing/NA); no range is reported.",
                   index),
      sprintf("Map of RGB index %s.", index), legend = index,
      diverging = TRUE, midpoint = 0))
  }
  if (!inherits(x, "pheno_texture"))
    stop("OmniPhenoR: texture plotting expects a pheno_texture object.",
         call. = FALSE)
  ggplot2::autoplot(x, method = texture_method)
}

.pres_md_escape <- function(z) {
  # Title/alt text must render as literal text: newlines collapsed (no
  # injected headings), HTML metacharacters entity-escaped (& < >), and
  # Markdown punctuation backslash-escaped (emphasis, code, links/images,
  # headings, tables, strikethrough, math), so nothing in the title can
  # become markup.
  z <- gsub("[\r\n]+", " ", as.character(z))
  z <- gsub("&", "&amp;", z, fixed = TRUE)
  z <- gsub("<", "&lt;", z, fixed = TRUE)
  z <- gsub(">", "&gt;", z, fixed = TRUE)
  for (ch in strsplit("\\`*_[](){}#|~^!$", "", fixed = TRUE)[[1]])
    z <- gsub(ch, paste0("\\", ch), z, fixed = TRUE)
  trimws(z)
}
.pres_md_table <- function(df, max_rows = 25L) {
  df <- as.data.frame(df)
  if (!nrow(df)) return("_No rows stored._")
  shown <- utils::head(df, max_rows)
  fmt <- function(v) {
    out <- if (is.numeric(v)) format(signif(v, 6), trim = TRUE)
           else as.character(v)
    out[is.na(v)] <- "NA"
    gsub("\\|", "\\\\|", gsub("[\r\n]+", " ", out))
  }
  cols <- lapply(shown, fmt)
  header <- paste0("| ", paste(names(shown), collapse = " | "), " |")
  sep <- paste0("|", paste(rep("---", ncol(shown)), collapse = "|"), "|")
  body <- vapply(seq_len(nrow(shown)), function(i)
    paste0("| ", paste(vapply(cols, function(cc) cc[i], character(1)),
                        collapse = " | "), " |"), character(1))
  note <- if (nrow(df) > max_rows)
    sprintf("\n\n_Showing %d of %d rows._", max_rows, nrow(df)) else ""
  paste0(paste(c(header, sep, body), collapse = "\n"), note)
}
.pres_settings_lines <- function(x) {
  # pheno_mask (and any atomic/matrix object) has no $ operator: settings
  # live in attributes there. Guarding this is what lets pheno_report()
  # work for masks instead of dying with "$ operator is invalid...".
  st <- if (is.list(x)) x$settings else NULL
  if (is.null(st) || !length(st)) {
    attrs <- attributes(x)
    keep <- setdiff(names(attrs), c("names", "class", "row.names", "dim",
                                    "dimnames"))
    if (length(keep))
      return(vapply(keep, function(nm)
        sprintf("- `%s`: %s", nm, .pres_safe_value(nm, attrs[[nm]])),
        character(1)))
    return("_No processing parameters are recorded in this object._")
  }
  flatten <- function(z, prefix = "") {
    out <- character()
    for (nm in names(z)) {
      v <- z[[nm]]
      key <- if (nzchar(prefix)) paste0(prefix, "$", nm) else nm
      if (is.list(v) && length(v)) out <- c(out, flatten(v, key))
      else out <- c(out, sprintf("- `%s`: %s", key, .pres_safe_value(nm, v)))
    }
    out
  }
  flatten(st)
}


# Save a report figure as PNG. The default ggplot2 device (ragg when
# available) can be broken on a machine where ragg is installed but its
# DLL/font stack fails; that must not silently become "no figure". Fall
# back explicitly to the base grDevices::png device before giving up.
# `device` is only for tests simulating a broken default device.
.pres_save_figure <- function(p, file, width = 7, height = 5, dpi = 150,
                              device = NULL) {
  attempt <- function(dev) tryCatch({
    if (is.null(dev))
      ggplot2::ggsave(file, p, width = width, height = height, dpi = dpi)
    else
      ggplot2::ggsave(file, p, width = width, height = height, dpi = dpi,
                      device = dev)
    file.exists(file) && isTRUE(file.info(file)$size > 0)
  }, error = function(e) FALSE)
  if (attempt(device)) return(list(ok = TRUE, fallback = FALSE))
  unlink(file)  # partial file from the failed device
  if (attempt(grDevices::png)) return(list(ok = TRUE, fallback = TRUE))
  unlink(file)
  list(ok = FALSE, fallback = TRUE)
}

#' Write a reproducible Markdown phenotyping report
#'
#' Builds a real report from the object: recorded parameters, QC/missing
#' counts, `glance()`/`tidy()` tables, an embedded PNG figure with alt text
#' when the object is plottable, and an interpretation generated from the
#' object's own numbers (with cautions). Unsupported objects are refused.
#'
#' @param x A supported result object (`pheno_pipeline`, `pheno_texture`,
#'   `pheno_project`, or any class with `autoplot`/`tidy`/`glance` methods).
#' @param file Output `.md` file. The figure is written next to it as
#'   `<file>_figure.png` and embedded by relative name.
#' @param title Report title (sanitized: newlines collapsed, HTML
#'   metacharacters entity-escaped and Markdown punctuation escaped, so a
#'   title renders as literal text and cannot inject headings or markup).
#'   A failed report leaves no orphan figure file behind.
#' @param overwrite Overwrite `file` (and its figure) if they exist.
#' @return Invisibly, the normalized file path.
#' @export
#' @examples
#' f <- tempfile(fileext = ".md")
#' p <- pheno_pipeline(pheno_data("leaf_rgb"), "leaf_area")
#' pheno_report(p, f)
#' file.exists(f)
#' f2 <- tempfile(fileext = ".md")
#' t2 <- pheno_texture(pheno_data("leaf_gray"), "first_order")
#' pheno_report(t2, f2, "Leaf texture")
#' readLines(f2, n = 4)
#' f3 <- tempfile(fileext = ".md")
#' pheno_report(pheno_project("trial"), f3, "Trial phenotyping")
#' file.info(f3)$size
pheno_report <- function(x, file = "OmniPhenoR_report.md",
                         title = "OmniPhenoR phenotyping report",
                         overwrite = FALSE) {
  supported <- c("pheno_mask", "pheno_prediction", "pheno_detection",
                 "pheno_instances", "pheno_disease", "pheno_texture",
                 "pheno_tiles", "pheno_growth", "pheno_growth_fit",
                 "pheno_repeated_fit", "pheno_series", "pheno_functional",
                 "pheno_pipeline", "pheno_model_fit", "pheno_project")
  if (!any(vapply(supported, function(cl) inherits(x, cl), logical(1))))
    stop(sprintf(paste0("OmniPhenoR: pheno_report() does not support objects ",
                        "of class '%s'. Supported: %s."),
                 paste(class(x), collapse = "/"),
                 paste(supported, collapse = ", ")), call. = FALSE)
  if (!is.character(file) || length(file) != 1L || is.na(file) || !nzchar(file))
    stop("OmniPhenoR: `file` must be a single non-empty path.", call. = FALSE)
  if (!is.character(title) || length(title) != 1L || is.na(title))
    stop("OmniPhenoR: `title` must be a single non-missing character string.",
         call. = FALSE)
  dir <- dirname(file)
  if (!dir.exists(dir))
    stop(sprintf("OmniPhenoR: output directory does not exist: %s", dir),
         call. = FALSE)
  fig_file <- sub("(\\.[^.]+)?$", "_figure.png", file)
  if (!isTRUE(overwrite) && (file.exists(file) || file.exists(fig_file)))
    stop(sprintf(paste0("OmniPhenoR: '%s' already exists; refusing to ",
                        "overwrite. Pass overwrite = TRUE to replace it."),
                 file), call. = FALSE)
  audit <- pheno_audit(x)
  cls <- class(x)[1]
  is_project <- inherits(x, "pheno_project")
  glance_tbl <- if (is_project)
    tibble::tibble(object_class = cls, study = x$study,
                   n_results = length(x$results),
                   n_acquisitions = length(x$acquisitions),
                   design_rows = if (is.null(x$design)) 0L else nrow(x$design))
  else .pres_glance(x)
  tidy_tbl <- if (is_project) glance_tbl else .pres_tidy(x)
  summ <- if (is_project) NULL else .pres_summary(x)
  reading <- if (is_project)
    sprintf("Project '%s' with %d result object(s) and %d acquisition(s).",
            x$study, length(x$results), length(x$acquisitions))
  else summ$reading
  cautions <- if (is_project)
    "Project containers hold provenance and results; interpret each stored result with its own summary."
  else summ$cautions
  # Everything that can fail (figure render, table/line assembly) happens
  # BEFORE anything is placed next to `file`: the figure is rendered to a
  # temporary file in the same directory, the Markdown is written to a
  # temporary file, the figure is moved into place and the Markdown last.
  # On any failure the temporaries (and a figure already moved without its
  # Markdown) are removed, so a failed report never leaves an orphan PNG.
  fig_tmp <- NULL; md_tmp <- NULL; fig_moved <- FALSE
  cleanup <- function() {
    if (!is.null(fig_tmp) && file.exists(fig_tmp)) unlink(fig_tmp)
    if (!is.null(md_tmp) && file.exists(md_tmp)) unlink(md_tmp)
    # A figure already moved into place is removed on ANY failure of the
    # Markdown write -- including when `file` itself is blocked by a
    # directory (file.exists(file) is then TRUE, which used to spare the
    # orphan q_figure.png under overwrite = TRUE).
    if (fig_moved && file.exists(fig_file) && !dir.exists(fig_file))
      unlink(fig_file)
  }
  result <- tryCatch({
    fig_lines <- character(); fig_written <- FALSE
    if (!is_project) {
      p <- tryCatch(ggplot2::autoplot(x), error = function(e) NULL)
      if (!is.null(p)) {
        fig_tmp <- tempfile(pattern = ".omnipheno_fig_", tmpdir = dir,
                            fileext = ".png")
        saved <- .pres_save_figure(p, fig_tmp, width = 7, height = 5,
                                   dpi = 150)
        if (isTRUE(saved$ok) && file.exists(fig_tmp) &&
            file.info(fig_tmp)$size > 0) {
          fig_written <- TRUE
          alt <- ggplot2::get_alt_text(p)
          if (is.null(alt) || !nzchar(alt)) alt <- sprintf("Figure for %s", cls)
          fig_lines <- c("## Figure", "",
                         sprintf("![%s](%s)", .pres_md_escape(alt),
                                 basename(fig_file)), "",
                         sprintf("_Alt text: %s_", .pres_md_escape(alt)),
                         if (isTRUE(saved$fallback))
                           "_Figure rendered with the fallback base PNG device (default graphics device unavailable)._"
                         else NULL, "")
        } else {
          unlink(fig_tmp); fig_tmp <- NULL
        }
      }
    }
    if (!fig_written && !is_project)
      fig_lines <- c("## Figure", "",
                     "_No figure could be rendered from this object._", "")
    qc_lines <- c(
      sprintf("- Object class: `%s`", cls),
      sprintf("- Rows/records in tidy table: %d", nrow(tidy_tbl)),
      if ("n_na" %in% names(glance_tbl))
        sprintf("- Missing values declared in glance: %s",
                format(glance_tbl$n_na[1])) else NULL,
      "- Missing values are shown explicitly in tables/figures, never dropped silently.")
    lines <- c(
      paste0("# ", .pres_md_escape(title)), "",
      paste0("**Generated:** ", audit$timestamp),
      paste0("**Object class:** `", cls, "`"),
      paste0("**R:** ", audit$R),
      paste0("**OmniPhenoR:** ", audit$package), "",
      "## Interpretation (generated from this object)", "",
      reading, "", "Cautions:", "", paste0("- ", cautions), "",
      "## Processing parameters recorded in the object", "",
      .pres_settings_lines(x), "",
      "## Quality control", "", qc_lines, "",
      "## Summary (glance)", "", .pres_md_table(glance_tbl), "",
      "## Results (tidy)", "", .pres_md_table(tidy_tbl), "",
      fig_lines,
      "## Acquisition and experimental context", "",
      "Document sensor, illumination, calibration target, scale, experimental unit, treatment, replicate, and acquisition time. (Not stored in this object unless listed above.)", "",
      "## Validation and sensitivity", "",
      "Run `pheno_validate()` and compare scientifically consequential processing choices rather than selecting thresholds only because they maximize a downstream p-value.", "",
      "## Reproducibility", "",
      "Store `pheno_audit()` output, source-image hashes, package versions, and frozen workflow settings with the analysis.")
    md_tmp <- tempfile(pattern = ".omnipheno_report_", tmpdir = dir,
                       fileext = ".md")
    writeLines(lines, md_tmp, useBytes = TRUE)
    move <- function(from, to) {
      if (file.exists(to) && !dir.exists(to)) unlink(to)
      isTRUE(suppressWarnings(file.rename(from, to))) && file.exists(to)
    }
    if (fig_written) {
      if (!move(fig_tmp, fig_file))
        stop(sprintf("OmniPhenoR: could not write figure file: %s", fig_file),
             call. = FALSE)
      fig_tmp <- NULL; fig_moved <- TRUE
    }
    if (!move(md_tmp, file))
      stop(sprintf("OmniPhenoR: could not write report file: %s", file),
           call. = FALSE)
    md_tmp <- NULL
    TRUE
  }, error = function(e) e)
  if (inherits(result, "error")) {
    cleanup()
    stop(conditionMessage(result), call. = FALSE)
  }
  invisible(normalizePath(file, winslash = "/", mustWork = TRUE))
}
