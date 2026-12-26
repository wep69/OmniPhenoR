# Presentation layer (Fase 2): theme, palette, autoplot/plot, tidy/glance,
# interpretive summary and print methods. No new Imports: ggplot2 + tibble only.

#' Colourblind-safe OmniPhenoR palette
#'
#' Okabe-Ito palette, safe for the common forms of colour-vision deficiency
#' and distinguishable in greyscale print when combined with linetype/shape.
#'
#' @param n Number of colours (recycled with a warning beyond 8).
#' @return Character vector of hex colours.
#' @export
#' @examples
#' pheno_palette(4)
pheno_palette <- function(n = 8L) {
  cols <- c("#0072B2", "#E69F00", "#009E73", "#CC79A7",
            "#56B4E9", "#D55E00", "#F0E442", "#000000")
  n <- as.integer(n)
  if (length(n) != 1L || is.na(n) || n < 1L)
    stop("OmniPhenoR: `n` must be a single positive integer.", call. = FALSE)
  if (n > length(cols))
    warning("OmniPhenoR: palette recycled beyond 8 categories; ",
            "consider grouping rare categories.", call. = FALSE)
  rep(cols, length.out = n)
}

.pres_palette <- function(n=8L) suppressWarnings(pheno_palette(n))
.pres_shapes <- function(n) rep(c(16,17,15,3,7,8,4,1), length.out=max(1L,n))

#' OmniPhenoR ggplot2 theme
#'
#' @param base_size Base font size.
#' @return A ggplot2 theme object.
#' @export
#' @examples
#' ggplot2::ggplot(data.frame(x = 1, y = 1), ggplot2::aes(x, y)) +
#'   ggplot2::geom_point() + theme_pheno()
theme_pheno <- function(base_size = 11) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      plot.subtitle = ggplot2::element_text(colour = "grey30"),
      plot.caption = ggplot2::element_text(colour = "grey30", hjust = 0),
      # Title/caption span the whole plot, not the panel: with
      # coord_equal() on a square canvas (empty detection/instances)
      # the panel is narrow and panel-aligned captions ran off the
      # right edge of a 7 x 5 in figure.
      plot.title.position = "plot",
      plot.caption.position = "plot",
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "right"
    )
}

.pres_na_col <- "#762A83"  # dark purple: distinct from light-grey background
# and from every Okabe-Ito palette colour; drawn with a black outline.
.pres_fg_percent <- function(m) {
  m <- as.matrix(m)
  if (!any(is.finite(m))) return(NA_real_)
  100 * mean(m != 0, na.rm = TRUE)
}
.pres_fg_sentence <- function(m, what = "Foreground") {
  pct <- .pres_fg_percent(m)
  if (is.na(pct))
    sprintf(paste0("%s fraction is undefined: the mask has no finite ",
                   "pixels (all missing/NA), so no percentage is reported."),
            what)
  else sprintf("%s covers %.1f%% of finite pixels.", what, pct)
}
.pres_na_discarded <- function(n_na, what = "value(s)") {
  if (isTRUE(n_na > 0))
    sprintf("Missing (NA): %d %s discarded from the plotted data (counted here, not drawn).",
            as.integer(n_na), what)
  else "Missing (NA): 0 in the plotted data."
}
.pres_fmt <- function(z, digits = 4) {
  if (is.null(z) || !length(z) || all(is.na(z))) return("not recorded")
  format(signif(as.numeric(z[1]), digits), trim = TRUE)
}
.pres_caption <- function(..., n_na = NULL) {
  parts <- c(...)
  if (!is.null(n_na))
    parts <- c(parts, sprintf("Missing (NA): %d, shown explicitly where applicable.",
                               as.integer(n_na)))
  # Width 88 (was 95): at the caption size (8.8 pt for base_size 11) an
  # 88-character line fits a 7 in-wide figure with margin once the
  # caption is plot-aligned (theme_pheno()); 95 ran off the right edge
  # of the empty detection/instances canvases.
  paste(strwrap(paste(parts[nzchar(parts)], collapse = " "), width = 88),
        collapse = "\n")
}
.pres_downsample <- function(m, max_dim = 512L, what = "raster") {
  d <- dim(m)[1:2]
  step <- max(1L, as.integer(ceiling(max(d) / max_dim)))
  if (step > 1L) {
    warning(sprintf(paste0("OmniPhenoR: %s downsampled by factor %d for display ",
                           "(%dx%d shown of %dx%d); the stored object is unchanged."),
                    what, step, ceiling(d[1] / step), ceiling(d[2] / step),
                    d[1], d[2]), call. = FALSE)
    rows <- seq(1L, d[1], by = step); cols <- seq(1L, d[2], by = step)
    m <- if (length(dim(m)) == 3L) m[rows, cols, , drop = FALSE]
         else m[rows, cols, drop = FALSE]
  }
  m
}
# Validate/rescale an RGB array; returns list(img, n_na). 0-255 rescaled with
# warning; out-of-range is a package error; NA counted and warned.
.pres_check_image <- function(x) {
  if (!is.array(x) || length(dim(x)) != 3L || dim(x)[3] < 3L)
    stop("OmniPhenoR: image plotting expects an RGB array (rows x cols x >=3).",
         call. = FALSE)
  img <- x[, , 1:3, drop = FALSE]
  if (!is.numeric(img) && !is.logical(img))
    stop("OmniPhenoR: image values must be numeric in [0, 1] or [0, 255].",
         call. = FALSE)
  img <- array(as.numeric(img), dim = dim(img))
  n_na <- sum(!is.finite(img))
  fin <- img[is.finite(img)]
  if (!length(fin))
    stop("OmniPhenoR: image has no finite pixel values.", call. = FALSE)
  rng <- range(fin)
  if (rng[1] < 0 || rng[2] > 255)
    stop(sprintf(paste0("OmniPhenoR: image values must be in [0, 1] or [0, 255]; ",
                        "observed range is [%s, %s]."), .pres_fmt(rng[1]),
                 .pres_fmt(rng[2])), call. = FALSE)
  if (rng[2] > 1.0001) {
    warning("OmniPhenoR: image values look like 0-255; rescaled to [0, 1] for display.",
            call. = FALSE)
    img <- img / 255
  }
  if (n_na > 0L)
    warning(sprintf("OmniPhenoR: %d non-finite pixel value(s) rendered as transparent/missing.",
                    n_na), call. = FALSE)
  img[is.finite(img)] <- pmin(pmax(img[is.finite(img)], 0), 1)
  list(img = img, n_na = n_na)
}
.pres_image_layer <- function(x) {
  chk <- .pres_check_image(x)
  img <- .pres_downsample(chk$img, what = "image")
  nr <- dim(img)[1]; nc <- dim(img)[2]
  hex <- matrix("#00000000", nr, nc)
  ok <- is.finite(img[, , 1]) & is.finite(img[, , 2]) & is.finite(img[, , 3])
  hex[ok] <- grDevices::rgb(img[, , 1][ok], img[, , 2][ok], img[, , 3][ok])
  list(layer = ggplot2::annotation_raster(grDevices::as.raster(hex),
                                           xmin = 0.5, xmax = nc + 0.5,
                                           ymin = 0.5, ymax = nr + 0.5,
                                           interpolate = FALSE),
       nr = nr, nc = nc, n_na = chk$n_na,
       scale = list(step_rows = nr, step_cols = nc))
}
.pres_mat_df <- function(m) {
  data.frame(col = rep(seq_len(ncol(m)), each = nrow(m)),
             row = rep(seq_len(nrow(m)), ncol(m)),
             value = as.vector(m), stringsAsFactors = FALSE)
}
.pres_raster_axes <- function(nr, nc) {
  list(ggplot2::scale_x_continuous(limits = c(0.5, nc + 0.5), expand = c(0, 0)),
       ggplot2::scale_y_reverse(limits = c(nr + 0.5, 0.5), expand = c(0, 0)),
       ggplot2::coord_equal(),
       ggplot2::labs(x = "column (pixel)", y = "row (pixel)"))
}
# Categorical raster (mask-like). image optional overlay.
.pres_cat_raster <- function(cat_mat, levels, colours, title, subtitle,
                             caption, alt, image = NULL, alpha = 0.55,
                             legend = "category") {
  n_na <- sum(is.na(cat_mat))
  m <- .pres_downsample(cat_mat, what = "raster")
  df <- .pres_mat_df(m)
  df$value <- factor(ifelse(is.na(df$value), "missing (NA)", df$value),
                     levels = c(levels, "missing (NA)"))
  cols <- c(colours, "missing (NA)" = .pres_na_col)
  names(cols)[seq_along(levels)] <- levels
  overlay <- !is.null(image)
  p <- ggplot2::ggplot()
  if (overlay) {
    il <- .pres_image_layer(image)
    if (il$nr != nrow(m) || il$nc != ncol(m))
      warning("OmniPhenoR: overlay image dimensions differ from the raster; ",
              "both are drawn on their own pixel grid.", call. = FALSE)
    p <- p + il$layer
    # Background stays transparent over the image. The remaining cells are
    # an irregular subset of the grid, so geom_raster() would shift/drop
    # sparse foreground ("uneven intervals"); geom_tile() with unit width/
    # height draws every kept pixel at its own coordinates.
    df_plot <- df[df$value != levels[1] & df$value != "missing (NA)", ,
                  drop = FALSE]
    if (nrow(df_plot))
      p <- p + ggplot2::geom_tile(data = df_plot,
               ggplot2::aes(x = .data$col, y = .data$row, fill = .data$value),
               width = 1, height = 1, alpha = alpha)
    df_miss <- df[df$value == "missing (NA)", , drop = FALSE]
    if (nrow(df_miss))
      p <- p + ggplot2::geom_tile(data = df_miss,
               ggplot2::aes(x = .data$col, y = .data$row, fill = .data$value),
               width = 1, height = 1, alpha = 1)  # opaque: never washed out
  } else {
    p <- p + ggplot2::geom_raster(data = df,
             ggplot2::aes(x = .data$col, y = .data$row, fill = .data$value))
  }
  # Legend keys for levels with no drawn cells (e.g. background in an
  # overlay, missing when there is no NA) would otherwise be blank
  # swatches: an invisible zero-size tile per level forces every key to
  # be drawn with its fill/outline.
  plotted <- if (overlay) df[df$value != levels[1], , drop = FALSE] else df
  if (!all(c(levels, "missing (NA)") %in% unique(as.character(plotted$value)))) {
    dummy <- data.frame(col = 0.5, row = 0.5,
                        value = factor(c(levels, "missing (NA)"),
                                       levels = c(levels, "missing (NA)")))
    p <- p + ggplot2::geom_tile(data = dummy,
             ggplot2::aes(x = .data$col, y = .data$row, fill = .data$value),
             width = 0, height = 0, alpha = 0)
  }
  # Missing cells get a black outline (also in the legend swatch) so they
  # cannot be confused with the light-grey background.
  df_na <- df[df$value == "missing (NA)", c("col", "row"), drop = FALSE]
  if (nrow(df_na))
    p <- p + ggplot2::geom_tile(data = df_na,
             ggplot2::aes(x = .data$col, y = .data$row),
             width = 1, height = 1, fill = NA, colour = "black",
             linewidth = 0.35, inherit.aes = FALSE)
  n_lev <- length(levels) + 1L
  legend_note <- sprintf(paste0("Legend: '%s' is light grey with a grey ",
                                "outline%s; 'missing (NA)' is dark purple ",
                                "with a black outline, distinct from '%s'."),
                         levels[1],
                         if (overlay) " in the legend and transparent over the image" else "",
                         levels[1])
  p + ggplot2::scale_fill_manual(values = cols, drop = FALSE, na.value = .pres_na_col,
                             guide = ggplot2::guide_legend(override.aes = list(
                               alpha = 1, fill = unname(cols),
                               colour = c("#666666", rep(NA, n_lev - 2L), "black"),
                               linewidth = c(0.6, rep(0, n_lev - 2L), 1.1)))) +
    .pres_raster_axes(nrow(m), ncol(m)) + theme_pheno() +
    ggplot2::labs(title = title, subtitle = subtitle,
                  caption = .pres_caption(caption, legend_note, n_na = n_na),
                  fill = legend, alt = alt)
}
.pres_cont_raster <- function(m, title, subtitle, caption, alt, legend,
                              diverging = FALSE, midpoint = 0, limits = NULL) {
  n_na <- sum(!is.finite(m))
  mm <- .pres_downsample(m, what = "raster")
  df <- .pres_mat_df(mm)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$col, y = .data$row,
                                        fill = .data$value)) +
    ggplot2::geom_raster()
  p <- if (diverging)
    p + ggplot2::scale_fill_gradient2(low = "#0072B2", mid = "white",
                                      high = "#D55E00", midpoint = midpoint,
                                      na.value = .pres_na_col, limits = limits)
  else
    p + ggplot2::scale_fill_viridis_c(na.value = .pres_na_col, limits = limits)
  p + .pres_raster_axes(nrow(mm), ncol(mm)) + theme_pheno() +
    ggplot2::labs(title = title, subtitle = subtitle,
                  caption = .pres_caption(caption, n_na = n_na),
                  fill = legend, alt = alt)
}
.pres_plot_image <- function(x, title = "RGB image") {
  il <- .pres_image_layer(x)
  ggplot2::ggplot() + il$layer + .pres_raster_axes(il$nr, il$nc) +
    theme_pheno() +
    ggplot2::labs(title = title,
                  subtitle = sprintf("%d x %d pixels (rows x columns)", il$nr, il$nc),
                  caption = .pres_caption("Rendered with annotation_raster.",
                                          n_na = il$n_na),
                  alt = sprintf("RGB image, %d rows by %d columns.", il$nr, il$nc))
}

#' @importFrom ggplot2 autoplot
#' @export
ggplot2::autoplot

# ---- autoplot methods -------------------------------------------------------

#' Plot OmniPhenoR result objects
#'
#' `autoplot()` (ggplot2 generic, re-exported) and `plot()` methods for the
#' main result classes. Every figure carries a title, a subtitle with the
#' recorded parameters, a caption declaring missing values and whether any
#' uncertainty band is shown, a colourblind-safe palette and alt text
#' (`ggplot2::get_alt_text()`). Uncertainty is only drawn when it is stored
#' in the object; otherwise the caption says so instead of inventing a band.
#'
#' @param object,x Result object.
#' @param image Optional RGB array drawn under masks/boxes.
#' @param alpha Overlay opacity.
#' @param what For predictions: `"auto"`, `"probability"`, `"mask"` or
#'   `"uncertainty"`.
#' @param method For texture: method name; default is the first stored method.
#' @param ... Passed on / ignored.
#' @return A ggplot object.
#' @name pheno-autoplot
#' @examples
#' img <- pheno_data("leaf_rgb")
#' autoplot(pheno_segment(img), image = img)
#' autoplot(pheno_texture(pheno_data("leaf_gray"), "glcm"), method = "glcm")
#' plot(pheno_disease(img, leaf_mask = pheno_segment(img)))
NULL

#' @rdname pheno-autoplot
#' @export
autoplot.pheno_mask <- function(object, image = NULL, alpha = 0.55, ...) {
  m <- as.matrix(object)
  cat_mat <- matrix(ifelse(is.na(m), NA_character_,
                           ifelse(m != 0, "foreground", "background")),
                    nrow(m), ncol(m))
  idx <- attr(object, "index"); thr <- attr(object, "threshold")
  sub <- paste(c(if (!is.null(idx)) paste0("index: ", idx),
                 if (!is.null(thr)) paste0("threshold: ", .pres_fmt(thr)),
                 if (!is.null(attr(object, "direction")))
                   paste0("direction: ", attr(object, "direction")),
                 if (!is.null(attr(object, "min_size")))
                   paste0("min_size: ", attr(object, "min_size"))),
               collapse = "; ")
  if (!nzchar(sub)) sub <- "segmentation parameters not recorded in object"
  fg <- .pres_fg_percent(m)
  .pres_cat_raster(cat_mat, c("background", "foreground"),
                   c("#D9D9D9", "#009E73"), "Segmentation mask", sub,
                   paste(.pres_fg_sentence(m),
                         "No uncertainty is stored in a binary mask."),
                   if (is.na(fg))
                     sprintf("Binary mask %dx%d; foreground fraction undefined (all pixels missing).",
                             nrow(m), ncol(m))
                   else sprintf("Binary mask %dx%d; foreground %.1f%% of finite pixels.",
                                nrow(m), ncol(m), fg),
                   image = image, alpha = alpha, legend = "mask")
}

#' @rdname pheno-autoplot
#' @export
autoplot.pheno_prediction <- function(object, what = c("auto", "probability",
                                      "mask", "uncertainty"),
                                      image = NULL, alpha = 0.55, ...) {
  what <- match.arg(what)
  if (what == "auto")
    what <- if (!is.null(object$probability)) "probability" else "mask"
  sub <- paste(c(paste0("engine: ", object$engine %||% "not recorded"),
                 if (!is.null(object$threshold))
                   paste0("threshold: ", .pres_fmt(object$threshold)),
                 if (!is.null(object$model_id))
                   paste0("model: ", object$model_id)), collapse = "; ")
  if (what == "mask") {
    m <- object$mask %||% object$prediction
    if (is.null(m) || !is.matrix(m))
      stop("OmniPhenoR: prediction object stores no mask matrix.", call. = FALSE)
    cat_mat <- matrix(ifelse(is.na(m), NA_character_,
                             ifelse(m != 0, "foreground", "background")),
                      nrow(m), ncol(m))
    return(.pres_cat_raster(cat_mat, c("background", "foreground"),
             c("#D9D9D9", "#0072B2"), "Predicted mask", sub,
             paste(.pres_fg_sentence(m, "Predicted foreground"),
                   "Binary prediction; probability/uncertainty not shown in this view."),
             "Predicted binary mask.", image = image, alpha = alpha,
             legend = "prediction"))
  }
  m <- object[[what]]
  if (is.null(m) || !is.matrix(m))
    stop(sprintf("OmniPhenoR: prediction object stores no %s matrix; available: %s.",
                 what, paste(names(object)[!vapply(object, is.null, logical(1))],
                             collapse = ", ")), call. = FALSE)
  m <- as.matrix(m)
  fin <- m[is.finite(m)]
  # Declared policy: out-of-[0,1] probabilities are flagged INVALID in the
  # title/caption (not silently clipped to the [0,1] scale, not an error);
  # the colour scale is widened so the invalid values stay visible.
  n_out <- if (what == "probability") sum(fin < 0 | fin > 1) else 0L
  invalid <- n_out > 0L
  rng <- if (length(fin)) range(fin) else c(NA_real_, NA_real_)
  cap <- if (!length(fin))
    sprintf("%s has no finite pixels (all missing/NA); no range is reported.",
            what)
  else if (invalid)
    sprintf(paste0("INVALID probability: %d of %d finite pixel(s) lie ",
                   "outside [0, 1] (observed range [%.3f, %.3f]); these are ",
                   "not probabilities. The colour scale is widened beyond ",
                   "[0, 1] so the invalid values are shown, not clipped. ",
                   "No calibration is implied by this map."),
            n_out, length(fin), rng[1], rng[2])
  else
    sprintf("%s in [%.3f, %.3f] over finite pixels; no calibration is implied by this map.",
            what, rng[1], rng[2])
  .pres_cont_raster(m,
                    if (what == "probability" && invalid)
                      "Predicted probability (INVALID: values outside [0, 1])"
                    else if (what == "probability") "Predicted probability"
                    else "Prediction uncertainty",
                    sub, cap,
                    sprintf("%s map, %dx%d%s.", what, nrow(m), ncol(m),
                            if (invalid) "; invalid values outside [0, 1] flagged" else ""),
                    legend = what,
                    limits = if (what == "probability" && !invalid) c(0, 1)
                             else if (invalid) range(c(0, 1, rng)) else NULL)
}

#' @rdname pheno-autoplot
#' @export
autoplot.pheno_detection <- function(object, image = NULL, ...) {
  d <- as.data.frame(object$data)
  size <- object$image_size
  canvas_defaulted <- is.null(size) || length(size) < 2L ||
    any(!is.finite(size[1:2])) || any(size[1:2] <= 0)
  W <- if (!canvas_defaulted) size[1]
       else if (nrow(d) && any(is.finite(d$xmax))) max(d$xmax, na.rm = TRUE)
       else 100
  H <- if (!canvas_defaulted) size[2]
       else if (nrow(d) && any(is.finite(d$ymax))) max(d$ymax, na.rm = TRUE)
       else 100
  p <- ggplot2::ggplot()
  if (!is.null(image)) p <- p + .pres_image_layer(image)$layer
  if (nrow(d)) {
    d$label <- sprintf("%s %.2f", d$class, d$confidence)
    p <- p + ggplot2::geom_rect(
           data = d,
           ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax,
                        ymin = .data$ymin, ymax = .data$ymax,
                        colour = .data$class, fill = .data$class),
           alpha = 0.18, linewidth = 0.8) +
      ggplot2::geom_text(data = d,
           ggplot2::aes(x = .data$xmin + 1, y = .data$ymin + 1, label = .data$label,
                        colour = .data$class),
           hjust = 0, vjust = 1.1, size = 3, show.legend = FALSE) +
      ggplot2::scale_colour_manual(values = .pres_palette(
        max(1L, length(unique(d$class))))) +
      ggplot2::scale_fill_manual(values = .pres_palette(
        max(1L, length(unique(d$class)))))
  }
  conf <- if (nrow(d) && any(is.finite(d$confidence)))
    sprintf("Confidence range %.2f-%.2f (model score, not a calibrated probability).",
            min(d$confidence, na.rm = TRUE), max(d$confidence, na.rm = TRUE))
  else "No detections stored: this empty canvas is the honest figure, not a missing plot."
  if (!nrow(d))
    p <- p + ggplot2::annotate("text", x = W / 2, y = H / 2,
                               label = "No detections stored.")
  if (canvas_defaulted)
    conf <- paste(conf, sprintf(paste0("Canvas %sx%s defaulted/derived ",
                                       "because image_size was not recorded ",
                                       "in the object."), .pres_fmt(W), .pres_fmt(H)))
  # colour/fill labels only when those scales exist: labelling absent
  # scales makes ggplot2 emit a raw "Ignoring unknown labels" message.
  labs <- list(title = "Object detections",
               subtitle = sprintf("%d object(s); engine: %s; coordinates: %s",
                                  nrow(d), object$engine %||% "not recorded",
                                  object$coordinate_system %||% "pixel_xy"),
               caption = .pres_caption(conf,
                 n_na = if (nrow(d)) sum(is.na(d$confidence)) else 0L),
               x = "x (pixel)", y = "y (pixel)",
               alt = sprintf("Detection boxes for %d object(s) on a %sx%s canvas.",
                             nrow(d), .pres_fmt(W), .pres_fmt(H)))
  if (nrow(d)) { labs$colour <- "class"; labs$fill <- "class" }
  p + ggplot2::scale_x_continuous(limits = c(0, W), expand = c(0, 0)) +
    ggplot2::scale_y_reverse(limits = c(H, 0), expand = c(0, 0)) +
    ggplot2::coord_equal() + theme_pheno() +
    do.call(ggplot2::labs, labs)
}

#' @rdname pheno-autoplot
#' @export
autoplot.pheno_instances <- function(object, image = NULL, alpha = 0.65, ...) {
  masks <- object$masks
  if (!length(masks)) {
    # Honest empty figure (same policy as empty detection), not an error.
    size <- object$image_size
    canvas_defaulted <- is.null(size) || length(size) < 2L ||
      any(!is.finite(size[1:2])) || any(size[1:2] <= 0)
    nr <- if (canvas_defaulted) 100 else size[1]
    nc <- if (canvas_defaulted) 100 else size[2]
    p <- ggplot2::ggplot()
    if (!is.null(image)) p <- p + .pres_image_layer(image)$layer
    return(p +
      ggplot2::annotate("text", x = nc / 2, y = nr / 2,
                        label = "No instances stored.") +
      .pres_raster_axes(nr, nc) + theme_pheno() +
      ggplot2::labs(
        title = "Instance segmentation",
        subtitle = sprintf("0 instance(s); engine: %s",
                           object$engine %||% "not recorded"),
        caption = .pres_caption(
          paste("No instances stored: this empty canvas is the honest",
                "figure, not a missing plot.",
                if (canvas_defaulted)
                  sprintf(paste0("Canvas %sx%s defaulted because image_size ",
                                 "was not recorded in the object."), nr, nc)
                else ""),
          n_na = 0L),
        alt = "Empty instance canvas: no instances stored."))
  }
  nr <- nrow(masks[[1]]); nc <- ncol(masks[[1]])
  lab <- matrix(0L, nr, nc); cover <- matrix(0L, nr, nc)
  na_mat <- matrix(FALSE, nr, nc)
  for (i in seq_along(masks)) {
    mi <- as.matrix(masks[[i]])
    na_mat <- na_mat | is.na(mi)
    hit <- !is.na(mi) & mi != 0
    cover <- cover + hit
    lab[hit] <- i
  }
  d <- as.data.frame(object$data)
  labels <- vapply(seq_along(masks), function(i) {
    cls <- if ("class" %in% names(d)) d$class[i] else "instance"
    conf <- if ("confidence" %in% names(d) && is.finite(d$confidence[i]))
      sprintf(" %.2f", d$confidence[i]) else ""
    sprintf("%d: %s%s", i, cls, conf)
  }, character(1))
  cat_mat <- matrix(ifelse(na_mat & lab == 0, NA_character_,
                           ifelse(lab == 0, "background", labels[pmax(lab, 1)])),
                    nr, nc)
  .pres_cat_raster(cat_mat, c("background", labels),
                   c("#D9D9D9", .pres_palette(length(labels))),
                   "Instance segmentation",
                   sprintf("%d instance(s); engine: %s", length(masks),
                           object$engine %||% "not recorded"),
                   sprintf("Later instances overwrite earlier ones where they overlap (%d overlapped pixel(s)); confidence is a model score.",
                           sum(cover > 1)),
                   sprintf("Labelled masks for %d instance(s).", length(masks)),
                   image = image, alpha = alpha, legend = "instance")
}

#' @rdname pheno-autoplot
#' @export
autoplot.pheno_disease <- function(object, image = NULL, alpha = 0.6, ...) {
  s <- as.data.frame(object$summary)
  sev <- if ("severity_percent" %in% names(s)) s$severity_percent[1] else NA_real_
  st <- object$settings
  sub <- paste(c(if (!is.null(st$lesion_index))
                   paste0("lesion index: ", st$lesion_index),
                 if (!is.null(st$lesion_threshold))
                   paste0("threshold: ", .pres_fmt(st$lesion_threshold))),
               collapse = "; ")
  if (!is.null(object$leaf_mask) && !is.null(object$lesion_mask)) {
    leaf <- as.matrix(object$leaf_mask); les <- as.matrix(object$lesion_mask)
    cat_mat <- matrix(ifelse(is.na(leaf) | is.na(les), NA_character_,
                             ifelse(les != 0, "lesion",
                                    ifelse(leaf != 0, "healthy leaf",
                                           "background"))),
                      nrow(leaf), ncol(leaf))
    return(.pres_cat_raster(cat_mat, c("background", "healthy leaf", "lesion"),
             c("#D9D9D9", "#009E73", "#D55E00"),
             sprintf("Disease severity: %s%% of leaf area", .pres_fmt(sev, 3)),
             if (nzchar(sub)) sub else "lesion settings not recorded",
             "Severity is lesion pixels / leaf pixels in this image; it is not a field-level incidence estimate and carries no interval.",
             sprintf("Leaf and lesion masks; severity %s percent.", .pres_fmt(sev, 3)),
             image = image, alpha = alpha, legend = "tissue"))
  }
  long <- data.frame(measure = names(s), value = as.numeric(s[1, ]))
  ggplot2::ggplot(long, ggplot2::aes(x = .data$measure, y = .data$value)) +
    ggplot2::geom_col(fill = .pres_palette(1)) + theme_pheno() +
    ggplot2::labs(title = sprintf("Disease summary (severity %s%%)",
                                  .pres_fmt(sev, 3)),
                  subtitle = sub, x = NULL, y = "value (see measure)",
                  caption = .pres_caption("Masks not stored; summary values only. Units differ by measure."),
                  alt = "Bar chart of disease summary measures.")
}

# Texture: generic over stored methods/columns.
.pres_texture_frame <- function(object, method) {
  if (!method %in% names(object$results))
    stop(sprintf("OmniPhenoR: texture method '%s' was not calculated; available: %s.",
                 method, paste(names(object$results), collapse = ", ")),
         call. = FALSE)
  z <- object$results[[method]]
  if (is.list(z) && !is.data.frame(z)) {
    if (!is.null(z$histogram)) return(as.data.frame(z$histogram))
    if (!is.null(z$summary)) return(as.data.frame(z$summary))
    dfs <- Filter(is.data.frame, z)
    if (length(dfs)) return(as.data.frame(dfs[[1]]))
    stop(sprintf("OmniPhenoR: texture method '%s' stores no plottable table.",
                 method), call. = FALSE)
  }
  as.data.frame(z)
}
.pres_texture_long <- function(object, method = NULL) {
  methods <- if (is.null(method)) names(object$results) else method
  rows <- lapply(methods, function(mth) {
    d <- tryCatch(.pres_texture_frame(object, mth), error = function(e) NULL)
    if (is.null(d) || !nrow(d)) return(NULL)
    num <- names(d)[vapply(d, is.numeric, logical(1))]
    chr <- setdiff(names(d), num)
    do.call(rbind, lapply(num, function(v) {
      data.frame(method = mth, feature = v,
                 group = if (length(chr)) as.character(d[[chr[1]]])
                         else NA_character_,
                 value = as.numeric(d[[v]]), stringsAsFactors = FALSE)
    }))
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) out <- data.frame(method = character(), feature = character(),
                                      group = character(), value = numeric())
  tibble::as_tibble(out)
}

#' @rdname pheno-autoplot
#' @export
autoplot.pheno_texture <- function(object, method = NULL, ...) {
  if (is.null(method)) method <- names(object$results)[1]
  d <- .pres_texture_frame(object, method)
  others <- setdiff(names(object$results), method)
  sub <- sprintf("method: %s%s", method,
                 if (length(others))
                   sprintf(" (also stored: %s; use method= to view)",
                           paste(others, collapse = ", ")) else "")
  cap <- "Descriptive texture summaries; no uncertainty interval is stored."
  alt <- sprintf("Texture summary plot for method %s.", method)
  # NA in the plotted table is counted, discarded before drawing (so
  # ggplot2 never drops rows silently) and declared in every caption.
  num_all <- names(d)[vapply(d, is.numeric, logical(1))]
  n_na_cells <- if (length(num_all))
    sum(!is.finite(as.matrix(d[, num_all, drop = FALSE]))) else 0L
  # Histogram-shaped results (lbp/hog).
  if (all(c("probability") %in% names(d)) &&
      any(c("code", "angle_mid", "bin") %in% names(d))) {
    xcol <- intersect(c("angle_mid", "code", "bin"), names(d))[1]
    keep <- is.finite(d[[xcol]]) & is.finite(d$probability)
    n_na_hist <- sum(!keep)
    return(ggplot2::ggplot(d[keep, , drop = FALSE],
                           ggplot2::aes(x = .data[[xcol]],
                                        y = .data$probability)) +
      ggplot2::geom_col(fill = .pres_palette(1)) + theme_pheno() +
      ggplot2::labs(title = sprintf("Texture: %s histogram", method),
                    subtitle = sub,
                    caption = .pres_caption(cap,
                      .pres_na_discarded(n_na_hist, "histogram row(s)")),
                    x = xcol, y = "probability", alt = alt))
  }
  num <- names(d)[vapply(d, is.numeric, logical(1))]
  x_candidates <- intersect(c("angle", "wavelength", "distance", "filter"),
                            names(d))
  if (nrow(d) == 1L || !length(x_candidates)) {
    feats <- setdiff(num, "n")
    if (!length(feats))
      stop(sprintf("OmniPhenoR: texture method '%s' has no numeric features to plot.",
                   method), call. = FALSE)
    long <- data.frame(feature = feats,
                       value = vapply(feats, function(v)
                         if (any(is.finite(d[[v]])))
                           mean(d[[v]][is.finite(d[[v]])]) else NA_real_,
                         numeric(1)),
                       stringsAsFactors = FALSE)
    n_na_feat <- sum(!is.finite(as.matrix(d[, feats, drop = FALSE])))
    dropped <- long$feature[!is.finite(long$value)]
    long <- long[is.finite(long$value), , drop = FALSE]
    long$feature <- factor(long$feature, levels = long$feature[order(long$value)])
    return(ggplot2::ggplot(long, ggplot2::aes(x = .data$value,
                                              y = .data$feature)) +
      ggplot2::geom_col(fill = .pres_palette(1)) + theme_pheno() +
      ggplot2::labs(title = sprintf("Texture: %s features", method),
                    subtitle = sub,
                    caption = .pres_caption(cap,
                      "Features have different scales; compare within a feature, not across bars.",
                      .pres_na_discarded(n_na_feat, "feature value(s)"),
                      if (length(dropped))
                        sprintf("Feature(s) with no finite value, not drawn: %s.",
                                paste(dropped, collapse = ", ")) else ""),
                    x = "value (feature-specific scale)", y = NULL, alt = alt))
  }
  xcol <- if ("angle" %in% names(d)) "angle" else x_candidates[1]
  group_col <- setdiff(intersect(c("distance", "wavelength", "filter"),
                                 names(d)), xcol)
  ycols <- setdiff(num, c(xcol, group_col))
  if (!length(ycols)) ycols <- setdiff(num, xcol)
  long <- do.call(rbind, lapply(ycols, function(v) {
    data.frame(x = d[[xcol]], feature = v, value = as.numeric(d[[v]]),
               group = if (length(group_col)) factor(d[[group_col[1]]])
                       else factor("all"), stringsAsFactors = FALSE)
  }))
  x_ok <- if (is.numeric(long$x)) is.finite(long$x)
          else !is.na(long$x) & nzchar(as.character(long$x))
  keep <- x_ok & is.finite(long$value)
  n_na_long <- sum(!keep)
  long <- long[keep, , drop = FALSE]
  p <- ggplot2::ggplot(long, ggplot2::aes(x = .data$x, y = .data$value,
                                          colour = .data$group,
                                          linetype = .data$group,
                                          group = .data$group)) +
    ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::facet_wrap(~feature, scales = "free_y") +
    ggplot2::scale_colour_manual(values = .pres_palette(
      max(1L, length(unique(long$group))))) + theme_pheno() +
    ggplot2::labs(title = sprintf("Texture: %s", method), subtitle = sub,
                  caption = .pres_caption(cap, "Free y-scales per feature.",
                    .pres_na_discarded(n_na_long, "plotted value(s)")),
                  x = xcol, y = "value",
                  colour = if (length(group_col)) group_col[1] else "series",
                  linetype = if (length(group_col)) group_col[1] else "series",
                  alt = alt)
  p
}

#' @rdname pheno-autoplot
#' @export
autoplot.pheno_tiles <- function(object, ...) {
  idx <- as.data.frame(object$index)
  idx$valid_fraction <- (idx$valid_height * idx$valid_width) /
    (object$tile_size[1] * object$tile_size[2])
  src <- object$source_dim
  coord_cols <- c("row_start", "row_end", "col_start", "col_end")
  keep <- stats::complete.cases(idx[, coord_cols, drop = FALSE])
  n_na_tiles <- sum(!keep) + sum(!is.finite(idx$valid_fraction[keep]))
  # A missing tile id is missing data too: counted over all tiles and
  # declared in the caption, never rendered as a silent "TNA" label.
  n_na_id <- if ("tile" %in% names(idx)) sum(is.na(idx$tile)) else 0L
  idx <- idx[keep, , drop = FALSE]
  # Padding is only claimed when a tile really is short of tile_size;
  # padded=TRUE with an exact fit (or overlap-adjusted starts) pads nothing.
  short <- idx$valid_height < object$tile_size[1] |
           idx$valid_width < object$tile_size[2]
  n_short <- sum(short, na.rm = TRUE)
  pad_note <- if (n_short == 0L && n_na_tiles > 0L)
    paste("No padding among tiles with a recorded valid size;",
          "tiles with missing valid size are shown in dark purple (label NA).")
  else if (n_short == 0L)
    "No padding: every tile is fully valid (valid fraction 1 for all tiles)."
  else if (isTRUE(object$padded))
    sprintf(paste0("%d of %d tile(s) include padded pixels ",
                   "(valid fraction < 1); fill is the valid (non-padded) ",
                   "fraction of each tile."), n_short, nrow(idx))
  else
    sprintf(paste0("%d of %d edge tile(s) are smaller than tile_size ",
                   "(pad = FALSE, so no padded pixels); fill is the valid ",
                   "fraction of tile_size."), n_short, nrow(idx))
  # Legible, unambiguous labels: "T<id>" plus valid percent, on a white
  # label background; omitted (and declared) when there are too many.
  show_labels <- nrow(idx) <= 60L
  # Compact labels (id only when fully valid) so centres of overlapping
  # tiles do not collide into an unreadable cluster.
  id_label <- ifelse(is.na(idx$tile), "id NA", paste0("T", idx$tile))
  idx$label <- ifelse(is.finite(idx$valid_fraction) &
                        idx$valid_fraction >= 1,
                      id_label,
                      sprintf("%s\n%s", id_label,
                              ifelse(is.finite(idx$valid_fraction),
                                     sprintf("%d%%",
                                             round(100 * idx$valid_fraction)),
                                     "NA")))
  p <- ggplot2::ggplot(idx) +
    ggplot2::geom_rect(ggplot2::aes(xmin = .data$col_start - 0.5,
                                    xmax = .data$col_end + 0.5,
                                    ymin = .data$row_start - 0.5,
                                    ymax = .data$row_end + 0.5,
                                    fill = .data$valid_fraction),
                       colour = "white", alpha = 0.85)
  if (show_labels)
    p <- p + ggplot2::geom_label(
      ggplot2::aes(x = (.data$col_start + .data$col_end) / 2,
                   y = (.data$row_start + .data$row_end) / 2,
                   label = .data$label),
      size = 3, fill = "white", alpha = 0.75, colour = "black",
      label.padding = ggplot2::unit(0.12, "lines"), linewidth = 0.2)
  p + ggplot2::scale_fill_viridis_c(limits = c(0, 1), na.value = .pres_na_col) +
    ggplot2::scale_y_reverse() + ggplot2::coord_equal() + theme_pheno() +
    ggplot2::labs(title = "Image tiles",
                  subtitle = sprintf("%d tile(s) of %dx%d, overlap %s; source %s",
                                     nrow(idx), object$tile_size[1],
                                     object$tile_size[2],
                                     paste(object$overlap, collapse = "x"),
                                     paste(src, collapse = "x")),
                  caption = .pres_caption(pad_note,
                    "Labels give tile id, plus valid percent when below 100%.",
                    if (!show_labels)
                      sprintf("Tile labels omitted for legibility (%d tiles > 60).",
                              nrow(idx)) else "",
                    "Overlap regions belong to more than one tile.",
                    if (n_na_tiles > 0L)
                      sprintf(paste0("Missing (NA): %d tile coordinate/",
                                     "valid-fraction value(s); affected tiles ",
                                     "are shown in dark purple with label NA ",
                                     "(or omitted if coordinates are missing), ",
                                     "counted here."), n_na_tiles)
                    else "",
                    if (n_na_id > 0L)
                      sprintf(paste0("Missing (NA) tile id: %d tile(s) have ",
                                     "no recorded id; %s, counted here."),
                              n_na_id,
                              if (show_labels)
                                "their labels read 'id NA' (not 'TNA')"
                              else "labels are omitted above")
                    else "",
                    if (n_na_tiles == 0L && n_na_id == 0L)
                      "Missing (NA): 0 in the plotted data (coordinates, valid fraction and tile id)."
                    else ""),
                  x = "column (pixel)", y = "row (pixel)",
                  fill = "valid fraction",
                  alt = sprintf("Tile grid with %d tiles.", nrow(idx)))
}

.pres_growth_curve <- function(fit, grid) {
  # fit: nls/lm/smooth.spline or pheno_growth_fit; returns numeric or NULL.
  tryCatch({
    if (inherits(fit, "pheno_growth_fit")) {
      if (identical(fit$model, "spline")) stats::predict(fit$fit, grid)$y
      else as.numeric(stats::predict(fit$fit, newdata = data.frame(t = grid)))
    } else if (inherits(fit, "smooth.spline")) {
      stats::predict(fit, grid)$y
    } else {
      # pheno_growth fits are nls with predictor named in the call; try t/time/x.
      for (nm in c("t", "time", "x")) {
        nd <- data.frame(grid); names(nd) <- nm
        v <- tryCatch(as.numeric(stats::predict(fit, newdata = nd)),
                      error = function(e) NULL)
        if (!is.null(v) && length(v) == length(grid) && any(is.finite(v)))
          return(v)
      }
      NULL
    }
  }, error = function(e) NULL)
}

#' @rdname pheno-autoplot
#' @export
autoplot.pheno_growth <- function(object, ...) {
  d <- as.data.frame(object$data)
  tcol <- object$time; vcol <- object$value
  gcol <- if (length(object$group) && object$group %in% names(d))
    object$group else NULL
  obs <- data.frame(time = as.numeric(d[[tcol]]), value = as.numeric(d[[vcol]]),
                    series = if (!is.null(gcol)) as.character(d[[gcol]])
                             else "series", stringsAsFactors = FALSE)
  grid <- seq(min(obs$time, na.rm = TRUE), max(obs$time, na.rm = TRUE),
              length.out = 100)
  curves <- list(); n_fail <- 0L
  for (nm in names(object$fits)) {
    f <- object$fits[[nm]]
    if (inherits(f, "pheno_growth_failure")) { n_fail <- n_fail + 1L; next }
    y <- .pres_growth_curve(f, grid)
    if (is.null(y)) { n_fail <- n_fail + 1L; next }
    curves[[nm]] <- data.frame(time = grid, value = y, series = nm,
                               stringsAsFactors = FALSE)
  }
  nser <- length(unique(obs$series))
  p <- ggplot2::ggplot(obs, ggplot2::aes(x = .data$time, y = .data$value,
                                         colour = .data$series,
                                         shape = .data$series)) +
    ggplot2::geom_point(alpha = 0.8)
  if (length(curves))
    p <- p + ggplot2::geom_line(data = do.call(rbind, curves),
                                ggplot2::aes(x = .data$time, y = .data$value,
                                             colour = .data$series,
                                             linetype = .data$series),
                                inherit.aes = FALSE)
  p + ggplot2::scale_colour_manual(values = .pres_palette(max(1L, nser))) +
    ggplot2::scale_shape_manual(values = .pres_shapes(nser)) +
    theme_pheno() +
    ggplot2::labs(title = sprintf("Growth curves (%s)", object$model),
                  subtitle = sprintf("%d series; points are observations, lines are fitted curves",
                                     nser),
                  caption = .pres_caption(
                    sprintf("No confidence band: the fitted object does not store interval estimates. %d fit(s) failed or could not be predicted and are not drawn.",
                            n_fail),
                    if (nser > 8L)
                      sprintf(paste0("Palette recycled: %d series exceed the ",
                                     "8-colour palette, so colours, shapes and ",
                                     "linetypes repeat and series sharing a ",
                                     "colour are not distinguishable by colour ",
                                     "alone; group or facet the series."), nser)
                    else "",
                    n_na = sum(!is.finite(obs$value))),
                  x = tcol, y = vcol, colour = "series", shape = "series",
                  linetype = "series",
                  alt = sprintf("Observed points and %s fitted growth curves for %d series.",
                                object$model, nser))
}

#' @rdname pheno-autoplot
#' @export
autoplot.pheno_growth_fit <- function(object, ...) {
  obs <- data.frame(time = object$time, value = object$value)
  grid <- seq(min(obs$time), max(obs$time), length.out = 100)
  curve <- data.frame(time = grid, value = .pres_growth_curve(object, grid))
  p <- ggplot2::ggplot(obs, ggplot2::aes(x = .data$time, y = .data$value)) +
    ggplot2::geom_point(colour = .pres_palette(2)[2])
  band_note <- "No confidence band: this fit does not store interval estimates."
  if (inherits(object$fit, "lm")) {
    pr <- tryCatch(stats::predict(object$fit, newdata = data.frame(t = grid),
                                  interval = "confidence", level = 0.95),
                   error = function(e) NULL)
    if (!is.null(pr)) {
      band <- data.frame(time = grid, ymin = pr[, "lwr"], ymax = pr[, "upr"])
      p <- p + ggplot2::geom_ribbon(data = band,
               ggplot2::aes(x = .data$time, ymin = .data$ymin,
                            ymax = .data$ymax),
               fill = .pres_palette(1), alpha = 0.2, inherit.aes = FALSE)
      band_note <- "Shaded band is the 95% confidence interval for the mean response (lm predict)."
    }
  }
  p + ggplot2::geom_line(data = curve,
                         ggplot2::aes(x = .data$time, y = .data$value),
                         colour = .pres_palette(1), linewidth = 1,
                         inherit.aes = FALSE) +
    theme_pheno() +
    ggplot2::labs(title = sprintf("Growth fit (%s)", object$model),
                  subtitle = sprintf("n = %d observations", nrow(obs)),
                  caption = .pres_caption(band_note,
                                          n_na = sum(!is.finite(obs$value))),
                  x = "time", y = "value",
                  alt = sprintf("Observed points and fitted %s growth curve.",
                                object$model))
}

.pres_coef_table <- function(fit) {
  co <- tryCatch({
    s <- summary(fit)
    m <- if (!is.null(s$coefficients)) s$coefficients
         else if (!is.null(s$tTable)) s$tTable
         else NULL
    if (is.null(m) || !is.matrix(m)) return(NULL)
    data.frame(term = rownames(m), estimate = m[, 1],
               std_error = if (ncol(m) > 1) m[, 2] else NA_real_,
               stringsAsFactors = FALSE)
  }, error = function(e) NULL)
  co
}

#' @rdname pheno-autoplot
#' @export
autoplot.pheno_repeated_fit <- function(object, ...) {
  d <- object$data %||% tryCatch(object$fit$data, error = function(e) NULL)
  if (is.null(d) || !is.data.frame(d) ||
      !all(c(object$response, object$time) %in% names(d))) {
    co <- .pres_coef_table(object$fit)
    if (is.null(co))
      stop("OmniPhenoR: repeated fit stores neither data nor a coefficient table to plot.",
           call. = FALSE)
    co$term <- factor(co$term, levels = rev(co$term))
    return(ggplot2::ggplot(co, ggplot2::aes(x = .data$estimate,
                                            y = .data$term)) +
      ggplot2::geom_point(colour = .pres_palette(1)) +
      ggplot2::geom_errorbarh(ggplot2::aes(
        xmin = .data$estimate - 1.96 * .data$std_error,
        xmax = .data$estimate + 1.96 * .data$std_error), height = 0.2) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed") +
      theme_pheno() +
      ggplot2::labs(title = "Repeated-measures fixed effects",
                    subtitle = sprintf("engine: %s; correlation: %s",
                                       object$engine, object$correlation),
                    caption = .pres_caption("Points are estimates with Wald 95% intervals (estimate +/- 1.96 SE) from the stored fit; raw data were not stored in the object."),
                    x = "estimate", y = NULL,
                    alt = "Fixed-effect estimates with Wald intervals."))
  }
  d <- as.data.frame(d)
  grp <- if (!is.null(object$treatment) && object$treatment %in% names(d))
    as.character(d[[object$treatment]]) else rep("all", nrow(d))
  key <- interaction(grp, d[[object$time]], drop = TRUE)
  agg <- do.call(rbind, lapply(split(seq_len(nrow(d)), key), function(ii) {
    y <- as.numeric(d[[object$response]][ii]); y <- y[is.finite(y)]
    n <- length(y); m <- if (n) mean(y) else NA_real_
    se <- if (n > 1) stats::sd(y) / sqrt(n) else NA_real_
    crit <- if (n > 1) stats::qt(0.975, n - 1) else NA_real_
    data.frame(group = grp[ii[1]], time = as.numeric(d[[object$time]][ii[1]]),
               mean = m, ymin = m - crit * se, ymax = m + crit * se, n = n,
               stringsAsFactors = FALSE)
  }))
  ng <- length(unique(agg$group))
  ggplot2::ggplot(agg, ggplot2::aes(x = .data$time, y = .data$mean,
                                    colour = .data$group,
                                    linetype = .data$group,
                                    shape = .data$group, group = .data$group)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$ymin, ymax = .data$ymax,
                                      fill = .data$group),
                         alpha = 0.15, colour = NA) +
    ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::scale_colour_manual(values = .pres_palette(max(1L, ng))) +
    ggplot2::scale_fill_manual(values = .pres_palette(max(1L, ng))) +
    ggplot2::scale_shape_manual(values = .pres_shapes(ng)) +
    theme_pheno() +
    ggplot2::labs(title = "Repeated measures: observed group means",
                  subtitle = sprintf("engine: %s; correlation: %s; subject: %s",
                                     object$engine, object$correlation,
                                     object$subject),
                  caption = .pres_caption(
                    sprintf("Descriptive means with 95%% t intervals per time point (n per point %d-%d); these are not model-adjusted marginal means.",
                            min(agg$n), max(agg$n)),
                    n_na = sum(is.na(d[[object$response]]))),
                  x = object$time, y = object$response, colour = "group",
                  linetype = "group", shape = "group", fill = "group",
                  alt = "Observed group means over time with 95 percent intervals.")
}

#' @rdname pheno-autoplot
#' @export
autoplot.pheno_series <- function(object, ...) {
  spec <- attr(object, "pheno_series_columns")
  d <- as.data.frame(object)
  if (is.null(spec) || !all(c(spec$id, spec$time, spec$value) %in% names(d)))
    stop("OmniPhenoR: series object lacks its column specification; cannot plot.",
         call. = FALSE)
  grp_col <- spec$group
  if ((is.null(grp_col) || !grp_col %in% names(d)) && "treatment" %in% names(d))
    grp_col <- "treatment"
  plot_d <- data.frame(id = as.character(d[[spec$id]]),
                       time = as.numeric(d[[spec$time]]),
                       value = as.numeric(d[[spec$value]]),
                       trait = if (!is.null(spec$trait) && spec$trait %in% names(d))
                         as.character(d[[spec$trait]]) else "value",
                       group = if (!is.null(grp_col)) as.character(d[[grp_col]])
                               else "all",
                       stringsAsFactors = FALSE)
  ng <- length(unique(plot_d$group))
  p <- ggplot2::ggplot(plot_d, ggplot2::aes(x = .data$time, y = .data$value,
                                            group = .data$id,
                                            colour = .data$group,
                                            linetype = .data$group)) +
    ggplot2::geom_line(alpha = 0.7) + ggplot2::geom_point(size = 1.2) +
    ggplot2::scale_colour_manual(values = .pres_palette(max(1L, ng))) +
    theme_pheno() +
    ggplot2::labs(title = "Longitudinal phenotyping series",
                  subtitle = sprintf("%d subject(s), %d observation(s)",
                                     length(unique(plot_d$id)), nrow(plot_d)),
                  caption = .pres_caption(
                    "One line per subject; gaps break the line. No smoothing or interval is added.",
                    n_na = sum(!is.finite(plot_d$value))),
                  x = spec$time, y = spec$value, colour = grp_col %||% "group",
                  linetype = grp_col %||% "group",
                  alt = "Longitudinal trajectories, one line per subject.")
  if (length(unique(plot_d$trait)) > 1L)
    p <- p + ggplot2::facet_wrap(~trait, scales = "free_y")
  p
}

#' @rdname pheno-autoplot
#' @export
autoplot.pheno_functional <- function(object, ...) {
  m <- object$matrix
  ids <- rownames(m) %||% as.character(seq_len(nrow(m)))
  long <- data.frame(id = rep(ids, ncol(m)),
                     time = rep(object$grid, each = nrow(m)),
                     value = as.vector(m), stringsAsFactors = FALSE)
  mean_d <- data.frame(time = object$grid,
                       value = colMeans(m, na.rm = TRUE))
  ggplot2::ggplot(long, ggplot2::aes(x = .data$time, y = .data$value,
                                     group = .data$id)) +
    ggplot2::geom_line(colour = "grey60", alpha = 0.7) +
    ggplot2::geom_point(colour = "grey60", size = 1) +
    ggplot2::geom_line(data = mean_d,
                       ggplot2::aes(x = .data$time, y = .data$value),
                       colour = .pres_palette(1), linewidth = 1.2,
                       inherit.aes = FALSE) +
    theme_pheno() +
    ggplot2::labs(title = "Functional trajectories",
                  subtitle = sprintf("%d curve(s) on a %d-point grid (%s interpolation); thick line is the pointwise mean",
                                     nrow(m), length(object$grid), object$method),
                  caption = .pres_caption(
                    "The mean line is descriptive; no confidence band is stored.",
                    n_na = sum(!is.finite(m))),
                  x = object$time, y = object$value,
                  alt = "Functional curves with pointwise mean.")
}

#' @rdname pheno-autoplot
#' @export
autoplot.pheno_pipeline <- function(object, ...) {
  inv <- .pres_pipeline_inventory(object)
  n_na_comp <- sum(!is.finite(inv$value))
  # NA *inside* a component (e.g. NA pixels in results$mask) is not a
  # missing component value, but it is still missing data behind the
  # summary bar: count and declare it, with its scope, in the caption.
  n_na_internal <- sum(inv$n_na_internal)
  internal_note <- if (n_na_internal > 0L)
    sprintf(paste0("Missing (NA) inside component(s): %d value(s)/pixel(s) ",
                   "(%s), counted here; component summaries use finite ",
                   "values only. Scope: mask/prediction pixels, array/table ",
                   "cells, texture values, disease summary."),
            n_na_internal,
            paste(sprintf("%s: %d", inv$component[inv$n_na_internal > 0L],
                          inv$n_na_internal[inv$n_na_internal > 0L]),
                  collapse = ", "))
  else paste0("Missing (NA) inside components: 0 (scope: mask/prediction ",
              "pixels, array/table cells, texture values, disease summary).")
  inv$label[!is.finite(inv$value)] <-
    paste0(inv$label[!is.finite(inv$value)], " (missing/NA, no bar drawn)")
  inv$value_plot <- ifelse(is.finite(inv$value), inv$value, 0)
  ggplot2::ggplot(inv, ggplot2::aes(x = .data$value_plot,
                                    y = .data$component)) +
    ggplot2::geom_col(fill = .pres_palette(1)) +
    ggplot2::geom_text(ggplot2::aes(label = .data$label), hjust = -0.05,
                       size = 3) +
    ggplot2::facet_wrap(~component, scales = "free", ncol = 1) +
    # Room for the value label drawn past the end of each bar, so it is
    # not clipped at the panel edge.
    ggplot2::scale_x_continuous(
      expand = ggplot2::expansion(mult = c(0.02, 0.55))) +
    theme_pheno() +
    ggplot2::theme(strip.text = ggplot2::element_blank()) +
    ggplot2::labs(title = sprintf("Pipeline results: %s", object$workflow),
                  subtitle = sprintf("%d result component(s)",
                                     length(object$results)),
                  caption = .pres_caption(
                    "Each panel has its own scale and unit (see label); values are not comparable across panels. Plot a component directly, e.g. autoplot(x$results$mask), for its figure.",
                    if (n_na_comp > 0L)
                      .pres_na_discarded(n_na_comp, "component value(s)")
                    else "Missing (NA) component values: 0.",
                    internal_note),
                  x = "value (component-specific unit)", y = NULL,
                  alt = sprintf("Summary of %s pipeline result components.",
                                object$workflow))
}
.pres_pipeline_inventory <- function(object) {
  rows <- lapply(names(object$results), function(nm) {
    z <- object$results[[nm]]
    val <- NA_real_; label <- paste(class(z), collapse = "/")
    # NA inside the component, counted separately from a missing
    # component value (a scalar NA is the latter, not the former).
    n_na_internal <- 0L
    if (is.numeric(z) && length(z) == 1L) {
      val <- as.numeric(z)
      label <- if (is.finite(val)) sprintf("%s = %s", nm, .pres_fmt(val))
               else sprintf("%s = NA (missing)", nm)
    } else if (inherits(z, "pheno_mask")) {
      val <- .pres_fg_percent(z)
      n_na_internal <- sum(is.na(z))
      label <- if (is.na(val)) "mask foreground = undefined (all pixels missing)"
               else sprintf("mask foreground = %.1f%%", val)
    } else if (inherits(z, "pheno_prediction")) {
      m <- z$mask %||% z$prediction
      val <- if (!is.null(m)) .pres_fg_percent(m) else NA_real_
      n_na_internal <- sum(is.na(m)) +
        if (!is.null(z$probability)) sum(is.na(z$probability)) else 0L
      label <- if (is.na(val)) "predicted foreground = undefined"
               else sprintf("predicted foreground = %.1f%%", val)
    } else if (inherits(z, "pheno_disease")) {
      val <- z$summary$severity_percent[1]
      n_na_internal <- sum(is.na(as.data.frame(z$summary)))
      label <- sprintf("severity = %s%%", .pres_fmt(val, 3))
    } else if (inherits(z, "pheno_texture")) {
      val <- length(z$results)
      n_na_internal <- tryCatch(
        sum(!is.finite(.pres_texture_long(z)$value)),
        error = function(e) 0L)
      label <- sprintf("texture methods = %d", val)
    } else if (is.array(z)) {
      val <- prod(dim(z)); label <- sprintf("%s array %s", nm,
                                            paste(dim(z), collapse = "x"))
      n_na_internal <- if (is.numeric(z) || is.logical(z))
        sum(!is.finite(z)) else sum(is.na(z))
    } else if (is.data.frame(z)) {
      val <- nrow(z); label <- sprintf("%s rows = %d", nm, val)
      n_na_internal <- sum(is.na(z))
    }
    data.frame(component = nm, value = val, label = label,
               n_na_internal = as.integer(n_na_internal),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

#' @rdname pheno-autoplot
#' @export
autoplot.pheno_model_fit <- function(object, ...) {
  h <- object$history
  if (is.null(h) || !is.data.frame(h) || !nrow(h)) {
    return(ggplot2::ggplot(data.frame(x = 0, y = 0),
                           ggplot2::aes(x = .data$x, y = .data$y)) +
      ggplot2::annotate("text", x = 0, y = 0,
                        label = "No training history is stored in this object.") +
      theme_pheno() +
      ggplot2::labs(title = sprintf("Model fit: %s", object$model_id %||% "unnamed"),
                    subtitle = sprintf("task: %s; architecture: %s",
                                       object$task %||% "not recorded",
                                       object$architecture %||% "not recorded"),
                    caption = .pres_caption("Nothing to plot: history is empty. This is declared, not imputed."),
                    x = NULL, y = NULL,
                    alt = "Empty plot: no training history stored."))
  }
  h <- as.data.frame(h)
  long <- do.call(rbind, lapply(intersect(c("train_loss", "validation_loss"),
                                          names(h)), function(v)
    data.frame(epoch = h$epoch, loss = h[[v]], series = v,
               stringsAsFactors = FALSE)))
  ggplot2::ggplot(long, ggplot2::aes(x = .data$epoch, y = .data$loss,
                                     colour = .data$series,
                                     linetype = .data$series,
                                     shape = .data$series)) +
    ggplot2::geom_line() + ggplot2::geom_point() +
    ggplot2::scale_colour_manual(values = .pres_palette(2)) +
    theme_pheno() +
    ggplot2::labs(title = sprintf("Training history: %s",
                                  object$model_id %||% "unnamed"),
                  subtitle = sprintf("task: %s; architecture: %s; %d epoch(s)",
                                     object$task %||% "not recorded",
                                     object$architecture %||% "not recorded",
                                     nrow(h)),
                  caption = .pres_caption(
                    "Loss curves are training diagnostics, not held-out accuracy.",
                    n_na = sum(is.na(long$loss))),
                  x = "epoch", y = "loss", colour = "series",
                  linetype = "series", shape = "series",
                  alt = "Training and validation loss by epoch.")
}

# plot() delegates to autoplot() and prints, like base graphics methods.
.pres_plot_method <- function(x, ...) {
  p <- ggplot2::autoplot(x, ...)
  print(p)
  invisible(p)
}
#' @rdname pheno-autoplot
#' @export
plot.pheno_mask <- function(x, ...) .pres_plot_method(x, ...)
#' @rdname pheno-autoplot
#' @export
plot.pheno_prediction <- function(x, ...) .pres_plot_method(x, ...)
#' @rdname pheno-autoplot
#' @export
plot.pheno_detection <- function(x, ...) .pres_plot_method(x, ...)
#' @rdname pheno-autoplot
#' @export
plot.pheno_instances <- function(x, ...) .pres_plot_method(x, ...)
#' @rdname pheno-autoplot
#' @export
plot.pheno_disease <- function(x, ...) .pres_plot_method(x, ...)
#' @rdname pheno-autoplot
#' @export
plot.pheno_texture <- function(x, ...) .pres_plot_method(x, ...)
#' @rdname pheno-autoplot
#' @export
plot.pheno_tiles <- function(x, ...) .pres_plot_method(x, ...)
#' @rdname pheno-autoplot
#' @export
plot.pheno_growth <- function(x, ...) .pres_plot_method(x, ...)
#' @rdname pheno-autoplot
#' @export
plot.pheno_growth_fit <- function(x, ...) .pres_plot_method(x, ...)
#' @rdname pheno-autoplot
#' @export
plot.pheno_repeated_fit <- function(x, ...) .pres_plot_method(x, ...)
#' @rdname pheno-autoplot
#' @export
plot.pheno_series <- function(x, ...) .pres_plot_method(x, ...)
#' @rdname pheno-autoplot
#' @export
plot.pheno_functional <- function(x, ...) .pres_plot_method(x, ...)
#' @rdname pheno-autoplot
#' @export
plot.pheno_pipeline <- function(x, ...) .pres_plot_method(x, ...)
#' @rdname pheno-autoplot
#' @export
plot.pheno_model_fit <- function(x, ...) .pres_plot_method(x, ...)

# ---- tidy / glance ----------------------------------------------------------

#' Tidy and glance methods for OmniPhenoR results
#'
#' Own generics (no extra Import) following the broom convention: `tidy()`
#' returns the detailed table, `glance()` a one-row summary. Both return
#' tibbles and declare `n`, the missing-value count and the unit whenever the
#' object records them; uncertainty columns appear only when the object
#' actually stores them.
#'
#' @param x Result object.
#' @param ... Passed on / ignored.
#' @return A tibble.
#' @name pheno-tidy-glance
#' @examples
#' m <- pheno_segment(pheno_data("leaf_rgb"))
#' tidy(m)
#' glance(m)
NULL

#' @rdname pheno-tidy-glance
#' @export
tidy <- function(x, ...) UseMethod("tidy")
#' @rdname pheno-tidy-glance
#' @export
glance <- function(x, ...) UseMethod("glance")

.pres_mask_counts <- function(m) {
  m <- as.matrix(m)
  tibble::tibble(
    category = c("background", "foreground", "missing (NA)"),
    n_pixels = c(sum(m == 0, na.rm = TRUE), sum(m != 0, na.rm = TRUE),
                  sum(is.na(m))),
    proportion = c(sum(m == 0, na.rm = TRUE), sum(m != 0, na.rm = TRUE),
                   sum(is.na(m))) / length(m),
    unit = "pixels")
}
.pres_tidy <- function(x) {
  cls <- class(x)[1]
  switch(cls,
    pheno_mask = {
      out <- .pres_mask_counts(x)
      out$index <- attr(x, "index") %||% NA_character_
      out$threshold <- attr(x, "threshold") %||% NA_real_
      out
    },
    pheno_prediction = {
      out <- .pres_mask_counts(x$mask %||% x$prediction)
      out$engine <- x$engine %||% NA_character_
      out$threshold <- x$threshold %||% NA_real_
      out
    },
    pheno_detection = {
      out <- tibble::as_tibble(as.data.frame(x$data))
      out$coordinate_unit <- if (identical(x$coordinate_system, "normalized_xy"))
        "normalized (0-1)" else "pixels"
      out
    },
    pheno_instances = {
      out <- tibble::as_tibble(as.data.frame(x$data))
      out$area_unit <- "pixels"
      out
    },
    pheno_disease = {
      s <- as.data.frame(x$summary)
      tibble::tibble(measure = names(s), value = as.numeric(s[1, ]),
                     unit = ifelse(grepl("percent", names(s)), "percent",
                                   "pixels"))
    },
    pheno_texture = .pres_texture_long(x),
    pheno_tiles = tibble::as_tibble(as.data.frame(x$index)),
    pheno_growth = {
      rows <- lapply(names(x$fits), function(nm) {
        f <- x$fits[[nm]]
        if (inherits(f, "pheno_growth_failure"))
          return(data.frame(series = nm, term = NA_character_,
                            estimate = NA_real_, std_error = NA_real_,
                            status = paste0("failed: ", f$error),
                            stringsAsFactors = FALSE))
        co <- .pres_coef_table(f)
        if (is.null(co))
          return(data.frame(series = nm, term = NA_character_,
                            estimate = NA_real_, std_error = NA_real_,
                            status = "fitted; coefficients not extractable",
                            stringsAsFactors = FALSE))
        data.frame(series = nm, co, status = "ok", stringsAsFactors = FALSE)
      })
      tibble::as_tibble(do.call(rbind, rows))
    },
    pheno_growth_fit = {
      co <- .pres_coef_table(x$fit)
      if (is.null(co))
        tibble::tibble(model = x$model, term = NA_character_,
                       estimate = NA_real_, std_error = NA_real_,
                       note = "coefficients not extractable from this fit")
      else tibble::as_tibble(cbind(model = x$model, co))
    },
    pheno_repeated_fit = {
      co <- .pres_coef_table(x$fit)
      if (is.null(co))
        tibble::tibble(term = NA_character_, estimate = NA_real_,
                       std_error = NA_real_,
                       note = "fixed effects not extractable from this fit")
      else tibble::as_tibble(co)
    },
    pheno_series = tibble::as_tibble(as.data.frame(x)),
    pheno_functional = {
      m <- x$matrix
      ids <- rownames(m) %||% as.character(seq_len(nrow(m)))
      tibble::tibble(id = rep(ids, ncol(m)),
                     time = rep(x$grid, each = nrow(m)),
                     value = as.vector(m))
    },
    pheno_pipeline = tibble::as_tibble(.pres_pipeline_inventory(x)),
    pheno_model_fit = {
      if (!is.null(x$history) && is.data.frame(x$history))
        tibble::as_tibble(as.data.frame(x$history))
      else tibble::tibble(epoch = integer(), train_loss = numeric(),
                          validation_loss = numeric())
    },
    stop(sprintf("OmniPhenoR: no tidy method for class '%s'.", cls),
         call. = FALSE))
}
.pres_glance <- function(x) {
  cls <- class(x)[1]
  base <- list(object_class = cls)
  extra <- switch(cls,
    pheno_mask = list(n = length(x), n_na = sum(is.na(x)),
                      n_row = nrow(x), n_col = ncol(x),
                      foreground_percent = .pres_fg_percent(x),
                      index = attr(x, "index") %||% NA_character_,
                      threshold = attr(x, "threshold") %||% NA_real_,
                      unit = "pixels"),
    pheno_prediction = {
      m <- x$mask %||% x$prediction
      list(n = length(m), n_na = sum(is.na(m)),
           foreground_percent = .pres_fg_percent(m),
           probability_mean = if (!is.null(x$probability))
             mean(x$probability, na.rm = TRUE) else NA_real_,
           uncertainty_mean = if (!is.null(x$uncertainty))
             mean(x$uncertainty, na.rm = TRUE) else NA_real_,
           engine = x$engine %||% NA_character_, unit = "pixels")
    },
    pheno_detection = list(n = nrow(x$data),
                           n_na = sum(is.na(x$data$confidence)),
                           n_classes = length(unique(x$data$class)),
                           confidence_mean = if (nrow(x$data))
                             mean(x$data$confidence, na.rm = TRUE) else NA_real_,
                           engine = x$engine %||% NA_character_,
                           unit = x$coordinate_system %||% "pixel_xy"),
    pheno_instances = list(n = nrow(x$data),
                           n_na = sum(is.na(x$data$confidence)),
                           total_area_px = sum(x$data$area_px, na.rm = TRUE),
                           engine = x$engine %||% NA_character_,
                           unit = "pixels"),
    pheno_disease = list(n = 1L, n_na = sum(is.na(x$summary)),
                         leaf_area_px = x$summary$leaf_area_px[1],
                         lesion_area_px = x$summary$lesion_area_px[1],
                         severity_percent = x$summary$severity_percent[1],
                         unit = "percent of leaf pixels"),
    pheno_texture = list(n = nrow(.pres_texture_long(x)),
                         n_na = sum(is.na(.pres_texture_long(x)$value)),
                         n_methods = length(x$results),
                         methods = paste(names(x$results), collapse = ", "),
                         unit = "feature-specific"),
    pheno_tiles = list(n = nrow(x$index), n_na = sum(is.na(x$index)),
                       source_dim = paste(x$source_dim, collapse = "x"),
                       tile_size = paste(x$tile_size, collapse = "x"),
                       overlap = paste(x$overlap, collapse = "x"),
                       unit = "pixels"),
    pheno_growth = list(n = nrow(x$data),
                        n_na = sum(is.na(x$data[[x$value]])),
                        n_series = length(x$fits),
                        n_failed = sum(vapply(x$fits, inherits, logical(1),
                                              "pheno_growth_failure")),
                        model = x$model, unit = x$value),
    pheno_growth_fit = list(n = length(x$time), n_na = sum(!is.finite(x$value)),
                            model = x$model,
                            value_min = min(x$value), value_max = max(x$value),
                            unit = "value"),
    pheno_repeated_fit = {
      d <- x$data %||% tryCatch(x$fit$data, error = function(e) NULL)
      list(n = if (is.data.frame(d)) nrow(d) else NA_integer_,
           n_na = if (is.data.frame(d) && x$response %in% names(d))
             sum(is.na(d[[x$response]])) else NA_integer_,
           engine = x$engine, correlation = x$correlation,
           response = x$response, unit = x$response)
    },
    pheno_series = {
      spec <- attr(x, "pheno_series_columns")
      list(n = nrow(x),
           n_na = if (!is.null(spec) && spec$value %in% names(x))
             sum(is.na(x[[spec$value]])) else NA_integer_,
           n_subjects = if (!is.null(spec) && spec$id %in% names(x))
             length(unique(x[[spec$id]])) else NA_integer_,
           time_min = if (!is.null(spec) && spec$time %in% names(x))
             min(x[[spec$time]], na.rm = TRUE) else NA_real_,
           time_max = if (!is.null(spec) && spec$time %in% names(x))
             max(x[[spec$time]], na.rm = TRUE) else NA_real_,
           unit = if (!is.null(spec)) spec$value else NA_character_)
    },
    pheno_functional = list(n = length(x$matrix),
                            n_na = sum(!is.finite(x$matrix)),
                            n_curves = nrow(x$matrix),
                            n_grid = length(x$grid), method = x$method,
                            unit = x$value),
    pheno_pipeline = {
      inv <- .pres_pipeline_inventory(x)
      list(n = length(x$results),
           n_na = sum(!is.finite(inv$value)) + sum(inv$n_na_internal),
           n_na_internal = sum(inv$n_na_internal),
           workflow = x$workflow,
           components = paste(names(x$results), collapse = ", "),
           unit = "component-specific")
    },
    pheno_model_fit = list(n = if (is.data.frame(x$history)) nrow(x$history)
                             else 0L,
                           n_na = if (is.data.frame(x$history))
                             sum(is.na(x$history)) else NA_integer_,
                           model_id = x$model_id %||% NA_character_,
                           task = x$task %||% NA_character_,
                           architecture = x$architecture %||% NA_character_,
                           unit = "epochs"),
    stop(sprintf("OmniPhenoR: no glance method for class '%s'.", cls),
         call. = FALSE))
  tibble::as_tibble(c(base, extra))
}
.pres_tidy_method <- function(x, ...) .pres_tidy(x)
.pres_glance_method <- function(x, ...) .pres_glance(x)
#' @rdname pheno-tidy-glance
#' @export
tidy.pheno_mask <- .pres_tidy_method
#' @rdname pheno-tidy-glance
#' @export
tidy.pheno_prediction <- .pres_tidy_method
#' @rdname pheno-tidy-glance
#' @export
tidy.pheno_detection <- .pres_tidy_method
#' @rdname pheno-tidy-glance
#' @export
tidy.pheno_instances <- .pres_tidy_method
#' @rdname pheno-tidy-glance
#' @export
tidy.pheno_disease <- .pres_tidy_method
#' @rdname pheno-tidy-glance
#' @export
tidy.pheno_texture <- .pres_tidy_method
#' @rdname pheno-tidy-glance
#' @export
tidy.pheno_tiles <- .pres_tidy_method
#' @rdname pheno-tidy-glance
#' @export
tidy.pheno_growth <- .pres_tidy_method
#' @rdname pheno-tidy-glance
#' @export
tidy.pheno_growth_fit <- .pres_tidy_method
#' @rdname pheno-tidy-glance
#' @export
tidy.pheno_repeated_fit <- .pres_tidy_method
#' @rdname pheno-tidy-glance
#' @export
tidy.pheno_series <- .pres_tidy_method
#' @rdname pheno-tidy-glance
#' @export
tidy.pheno_functional <- .pres_tidy_method
#' @rdname pheno-tidy-glance
#' @export
tidy.pheno_pipeline <- .pres_tidy_method
#' @rdname pheno-tidy-glance
#' @export
tidy.pheno_model_fit <- .pres_tidy_method
#' @rdname pheno-tidy-glance
#' @export
glance.pheno_mask <- .pres_glance_method
#' @rdname pheno-tidy-glance
#' @export
glance.pheno_prediction <- .pres_glance_method
#' @rdname pheno-tidy-glance
#' @export
glance.pheno_detection <- .pres_glance_method
#' @rdname pheno-tidy-glance
#' @export
glance.pheno_instances <- .pres_glance_method
#' @rdname pheno-tidy-glance
#' @export
glance.pheno_disease <- .pres_glance_method
#' @rdname pheno-tidy-glance
#' @export
glance.pheno_texture <- .pres_glance_method
#' @rdname pheno-tidy-glance
#' @export
glance.pheno_tiles <- .pres_glance_method
#' @rdname pheno-tidy-glance
#' @export
glance.pheno_growth <- .pres_glance_method
#' @rdname pheno-tidy-glance
#' @export
glance.pheno_growth_fit <- .pres_glance_method
#' @rdname pheno-tidy-glance
#' @export
glance.pheno_repeated_fit <- .pres_glance_method
#' @rdname pheno-tidy-glance
#' @export
glance.pheno_series <- .pres_glance_method
#' @rdname pheno-tidy-glance
#' @export
glance.pheno_functional <- .pres_glance_method
#' @rdname pheno-tidy-glance
#' @export
glance.pheno_pipeline <- .pres_glance_method
#' @rdname pheno-tidy-glance
#' @export
glance.pheno_model_fit <- .pres_glance_method

# ---- interpretive summary ---------------------------------------------------

#' Interpretive summaries for OmniPhenoR results
#'
#' `summary()` returns a structured `pheno_summary` object (reading,
#' cautions and the one-row `glance()` table) whose print method states what
#' the numbers mean and what they do not support. No uncertainty is invented:
#' where the object stores no interval, the cautions say so.
#'
#' @param object Result object.
#' @param x A `pheno_summary` object (print method).
#' @param ... Passed on / ignored.
#' @return A `pheno_summary` object.
#' @name pheno-summary
#' @examples
#' summary(pheno_segment(pheno_data("leaf_rgb")))
NULL

.pres_cautions <- list(
  pheno_mask = c("A binary mask carries no per-pixel uncertainty; foreground fraction moves with index/threshold choice, so report both (see subtitle of autoplot()).",
                 "Pixel counts are not physical areas until a scale calibration is applied."),
  pheno_prediction = c("Predicted probabilities are model scores; without a calibration study they are not frequencies.",
                        "Threshold choice trades false positives against false negatives; the stored threshold is part of the result."),
  pheno_detection = c("Confidence is a model score, not a calibrated probability of correctness.",
                       "Counts depend on the confidence threshold and non-maximum suppression used upstream."),
  pheno_instances = c("Overlapping instances overwrite each other in the label view; areas come from each stored mask.",
                       "Confidence is a model score, not a calibrated probability."),
  pheno_disease = c("Severity is lesion pixels over leaf pixels in this image, not field incidence.",
                     "No interval is stored; replication across leaves/plants is needed for inference."),
  pheno_texture = c("Texture features have incompatible scales; compare the same feature across images, not different features within an image.",
                     "Features depend on quantization, distances/orientations and the mask/ROI used."),
  pheno_tiles = c("Overlap regions are counted in more than one tile; merge before computing whole-image traits.",
                   "Padded border pixels are not observations."),
  pheno_growth = c("No interval band is stored; curve parameters need replication or resampling for inference.",
                    "Failed fits are listed in tidy(), not silently dropped."),
  pheno_growth_fit = c("A single-trajectory fit describes this series; it does not estimate between-plant variation."),
  pheno_repeated_fit = c("Observed-mean plots are descriptive; treatment inference belongs to the fitted model and its contrasts.",
                          "Check residual/correlation assumptions before interpreting p-values."),
  pheno_series = c("Trajectories are observations, not smoothed estimates; missing values break lines and are counted in glance()."),
  pheno_functional = c("Grid values are interpolated where observations were missing or off-grid; the method is recorded in the object.",
                        "The pointwise mean has no stored confidence band."),
  pheno_pipeline = c("Components have different units; the inventory plot is not a comparison across panels.",
                      "Inspect each component (mask, disease, texture) with its own autoplot/tidy before reporting."),
  pheno_model_fit = c("Training/validation loss is a diagnostic, not held-out accuracy; report an untouched test set for performance claims.")
)
.pres_reading <- function(x, g) {
  cls <- class(x)[1]
  switch(cls,
    pheno_mask = if (is.na(g$foreground_percent))
      sprintf(paste0("Foreground fraction is undefined: all %d pixels are ",
                     "missing (%d missing); index %s, threshold %s."),
              g$n, g$n_na, g$index, .pres_fmt(g$threshold))
      else sprintf("Foreground covers %.1f%% of %d pixels (%d missing); index %s, threshold %s.",
                         g$foreground_percent, g$n, g$n_na,
                         g$index, .pres_fmt(g$threshold)),
    pheno_prediction = sprintf("Predicted foreground %s of pixels; mean probability %s, mean uncertainty %s (NA means not stored).",
                                if (is.na(g$foreground_percent))
                                  "undefined (all pixels missing)"
                                else sprintf("%.1f%%", g$foreground_percent),
                                .pres_fmt(g$probability_mean),
                                .pres_fmt(g$uncertainty_mean)),
    pheno_detection = sprintf("%d detection(s) in %d class(es); mean confidence %s.",
                               g$n, g$n_classes, .pres_fmt(g$confidence_mean)),
    pheno_instances = sprintf("%d instance(s), total mask area %s pixels.",
                               g$n, .pres_fmt(g$total_area_px)),
    pheno_disease = sprintf("Severity %.2f%% (%s lesion of %s leaf pixels).",
                             g$severity_percent, .pres_fmt(g$lesion_area_px),
                             .pres_fmt(g$leaf_area_px)),
    pheno_texture = sprintf("%d texture method(s) stored (%s), %d feature values.",
                             g$n_methods, g$methods, g$n),
    pheno_tiles = sprintf("%d tile(s) over source %s; tile %s, overlap %s.",
                           g$n, g$source_dim, g$tile_size, g$overlap),
    pheno_growth = sprintf("%s fits for %d series (%d failed) from %d observations.",
                            g$model, g$n_series, g$n_failed, g$n),
    pheno_growth_fit = sprintf("%s fit on %d observations, values %s to %s.",
                                g$model, g$n, .pres_fmt(g$value_min),
                                .pres_fmt(g$value_max)),
    pheno_repeated_fit = sprintf("Repeated-measures fit (%s, %s correlation) for response %s.",
                                  g$engine, g$correlation, g$response),
    pheno_series = sprintf("%d observation(s) from %d subject(s), time %s to %s, %d missing value(s).",
                            g$n, g$n_subjects, .pres_fmt(g$time_min),
                            .pres_fmt(g$time_max), g$n_na),
    pheno_functional = sprintf("%d curve(s) on a %d-point grid (%s), %d missing grid value(s).",
                                g$n_curves, g$n_grid, g$method, g$n_na),
    pheno_pipeline = sprintf("Pipeline '%s' with components: %s.",
                              g$workflow, g$components),
    pheno_model_fit = sprintf("Model %s (%s, %s), %d epoch(s) of history.",
                               g$model_id, g$task, g$architecture, g$n),
    sprintf("Object of class %s.", cls))
}
.pres_summary <- function(object) {
  g <- .pres_glance(object)
  structure(list(object_class = class(object)[1],
                 reading = .pres_reading(object, g),
                 cautions = .pres_cautions[[class(object)[1]]] %||%
                   "Interpret within the design that produced this object.",
                 glance = g),
            class = "pheno_summary")
}
#' @rdname pheno-summary
#' @export
print.pheno_summary <- function(x, ...) {
  cat("<pheno_summary>", x$object_class, "\n")
  cat("Reading:", x$reading, "\n")
  cat("Cautions:\n")
  for (cc in x$cautions) cat(" -", cc, "\n")
  print(x$glance)
  invisible(x)
}
.pres_summary_method <- function(object, ...) .pres_summary(object)
#' @rdname pheno-summary
#' @export
summary.pheno_mask <- .pres_summary_method
#' @rdname pheno-summary
#' @export
summary.pheno_prediction <- .pres_summary_method
#' @rdname pheno-summary
#' @export
summary.pheno_detection <- .pres_summary_method
#' @rdname pheno-summary
#' @export
summary.pheno_instances <- .pres_summary_method
#' @rdname pheno-summary
#' @export
summary.pheno_disease <- .pres_summary_method
#' @rdname pheno-summary
#' @export
summary.pheno_texture <- .pres_summary_method
#' @rdname pheno-summary
#' @export
summary.pheno_tiles <- .pres_summary_method
#' @rdname pheno-summary
#' @export
summary.pheno_growth <- .pres_summary_method
#' @rdname pheno-summary
#' @export
summary.pheno_growth_fit <- .pres_summary_method
#' @rdname pheno-summary
#' @export
summary.pheno_repeated_fit <- .pres_summary_method
#' @rdname pheno-summary
#' @export
summary.pheno_series <- .pres_summary_method
#' @rdname pheno-summary
#' @export
summary.pheno_functional <- .pres_summary_method
#' @rdname pheno-summary
#' @export
summary.pheno_pipeline <- .pres_summary_method
#' @rdname pheno-summary
#' @export
summary.pheno_model_fit <- .pres_summary_method

#' Print methods for core result objects
#'
#' Compact one-screen summaries of the core OmniPhenoR result objects.
#' Each method prints the object's class and its headline dimensions or
#' counts and returns `x` invisibly; see the constructor of each class
#' (for example [pheno_segment()], [pheno_detect()] or
#' [pheno_experiment()]) for the full object structure, and
#' [pheno-summary] / [pheno-tidy-glance] for interpretive summaries and
#' tabular extraction where available.
#'
#' @param x Object to print.
#' @param ... Ignored.
#' @return Invisibly, `x`.
#' @name pheno-print-core
#' @examples
#' print(pheno_project("soybean_drought"))
#' print(pheno_experiment("demo", "Demo"))
#' print(pheno_segment(pheno_data("leaf_rgb")))
NULL

# ---- print methods for classes that previously dumped the raw list ---------
# Secrets are never printed: fields whose names look like credentials are
# shown as <redacted>, and functions/environments are described, not dumped.

#' Print methods for infrastructure objects
#'
#' Compact, secret-safe printing: credential-like fields are redacted and
#' functions/environments are described rather than dumped.
#'
#' @param x Object to print.
#' @param ... Ignored.
#' @return Invisibly, `x`.
#' @name pheno-print-infra
#' @examples
#' print(pheno_calibrate_scale(100, 50, "mm"))
#' print(pheno_access_policy("restricted"))
NULL

.pres_safe_value <- function(nm, v) {
  if (grepl("token|secret|password|passwd|api[_-]?key|credential|auth",
            nm, ignore.case = TRUE)) return("<redacted>")
  if (is.null(v)) return("NULL")
  if (is.function(v)) return("<function>")
  if (is.environment(v)) return("<environment>")
  if (is.data.frame(v)) return(sprintf("<%d x %d table>", nrow(v), ncol(v)))
  if (is.matrix(v) || is.array(v))
    return(sprintf("<array %s>", paste(dim(v), collapse = "x")))
  if (is.list(v)) return(sprintf("<list of %d: %s>", length(v),
                                 paste(utils::head(names(v), 6), collapse = ", ")))
  if (length(v) > 6L) return(sprintf("<%s of length %d>", class(v)[1], length(v)))
  paste(format(v), collapse = ", ")
}
.pres_print_generic <- function(x, fields = NULL) {
  cat(sprintf("<%s>\n", class(x)[1]))
  nms <- fields %||% names(x)
  if (is.data.frame(x) && is.null(fields)) {
    cat(sprintf("  %d row(s) x %d column(s): %s\n", nrow(x), ncol(x),
                paste(names(x), collapse = ", ")))
    print(utils::head(as.data.frame(x), 5))
    return(invisible(x))
  }
  for (nm in nms) {
    v <- tryCatch(x[[nm]], error = function(e) NULL)
    cat(sprintf("  %s: %s\n", nm, .pres_safe_value(nm, v)))
  }
  invisible(x)
}
#' @rdname pheno-print-infra
#' @export
print.pheno_access_policy <- function(x, ...) .pres_print_generic(x)
#' @rdname pheno-print-infra
#' @export
print.pheno_augmentation <- function(x, ...) {
  cat("<pheno_augmentation>\n")
  cat("  image:", paste(dim(x$image), collapse = "x"),
      " target:", if (is.null(x$target)) "NULL"
      else paste(dim(x$target), collapse = "x"), "\n")
  cat("  seed:", .pres_safe_value("seed", x$seed),
      " phenotype_preserving:", x$phenotype_preserving, "\n")
  if (is.data.frame(x$log))
    cat("  operations:", paste(x$log$operation[x$log$applied],
                                collapse = ", "), "\n")
  invisible(x)
}
#' @rdname pheno-print-infra
#' @export
print.pheno_brapi_request <- function(x, ...) {
  # URL may embed credentials in userinfo/query: strip both.
  url <- x$url %||% ""
  url <- sub("://[^/@]+@", "://<redacted>@", url)
  url <- sub("\\?.*$", "?<query redacted>", url)
  cat("<pheno_brapi_request>\n")
  cat("  method:", x$method %||% "GET", "\n  url:", url, "\n")
  cat("  version:", x$version %||% "not recorded",
      " authenticated:", isTRUE(x$authenticated), "\n")
  invisible(x)
}
#' @rdname pheno-print-infra
#' @export
print.pheno_catalog <- function(x, ...) .pres_print_generic(x)
#' @rdname pheno-print-infra
#' @export
print.pheno_events <- function(x, ...) .pres_print_generic(x)
#' @rdname pheno-print-infra
#' @export
print.pheno_fpca <- function(x, ...) {
  cat("<pheno_fpca>\n")
  cat("  components:", length(x$explained),
      " explained variance:", paste(round(x$explained, 3), collapse = ", "),
      "\n")
  cat("  curves:", if (is.data.frame(x$scores)) nrow(x$scores) else NA,
      " grid points:", length(x$grid), "\n")
  invisible(x)
}
#' @rdname pheno-print-infra
#' @export
print.pheno_growth_failure <- function(x, ...) {
  cat("<pheno_growth_failure>\n  error:", x$error %||% "unknown", "\n")
  invisible(x)
}
#' @rdname pheno-print-infra
#' @export
print.pheno_python_model_adapter <- function(x, ...) {
  cat("<pheno_python_model_adapter>\n")
  cat("  task:", x$task, "\n  classes:",
      paste(x$classes %||% "not recorded", collapse = ", "), "\n")
  cat("  predict: <function> (not printed)\n")
  md <- x$metadata
  if (length(md))
    for (nm in names(md))
      cat(sprintf("  metadata$%s: %s\n", nm, .pres_safe_value(nm, md[[nm]])))
  invisible(x)
}
#' @rdname pheno-print-infra
#' @export
print.pheno_scale <- function(x, ...) {
  cat("<pheno_scale>\n")
  cat(sprintf("  %s %s per pixel (%s pixels per %s)\n",
              .pres_fmt(x$units_per_pixel, 6), x$unit,
              .pres_fmt(x$pixels_per_unit, 6), x$unit))
  invisible(x)
}
#' @rdname pheno-print-infra
#' @export
print.pheno_schema <- function(x, ...) {
  cat("<pheno_schema> version", x$version, "\n")
  cat("  fields:", paste(names(x$fields), collapse = ", "), "\n")
  cat("  required:", paste(x$required, collapse = ", "), "\n")
  invisible(x)
}
#' @rdname pheno-print-infra
#' @export
print.pheno_snapshot <- function(x, ...) .pres_print_generic(
  x, c("label", "experiment_id", "study", "schema_version", "n_files", "created"))
#' @rdname pheno-print-infra
#' @export
print.pheno_storage <- function(x, ...) .pres_print_generic(x)
#' @rdname pheno-print-infra
#' @export
print.pheno_texture_multiscale <- function(x, ...) {
  cat("<pheno_texture_multiscale>\n")
  cat("  scales:", paste(x$scales, collapse = ", "),
      "\n  methods:", paste(x$methods, collapse = ", "), "\n")
  cat("  feature rows:", if (is.data.frame(x$features)) nrow(x$features)
      else NA, "\n")
  invisible(x)
}
#' @rdname pheno-print-infra
#' @export
print.pheno_variable <- function(x, ...) .pres_print_generic(x)
