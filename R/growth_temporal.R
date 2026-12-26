# Growth, smoothing, disease and phenology -------------------------------

.pheno_xy <- function(x, time = NULL, value = NULL) {
  if (inherits(x, "pheno_series")) {
    sp <- attr(x, "pheno_series_columns")
    return(list(time = as.numeric(x[[time %||% sp$time]]), value = x[[value %||% sp$value]]))
  }
  if (is.data.frame(x)) {
    if (is.null(time) || is.null(value)) stop("time and value column names are required.", call. = FALSE)
    return(list(time = as.numeric(x[[time]]), value = x[[value]]))
  }
  if (is.numeric(x) && is.numeric(time)) return(list(time = as.numeric(time), value = as.numeric(x)))
  stop("Supply a pheno_series/data.frame or numeric values with numeric time.", call. = FALSE)
}

.pheno_auc_numeric <- function(t, y, na_action = c("warn", "error", "omit")) {
  na_action <- match.arg(na_action)
  if (length(t) != length(y)) stop("time and value must have equal length.", call. = FALSE)
  ok <- is.finite(t) & is.finite(y)
  n_bad <- sum(!ok)
  if (n_bad > 0L) {
    msg <- sprintf(
      "%d non-finite time/value observation(s) cannot enter the trapezoidal AUC; %s",
      n_bad,
      if (na_action == "error") "refusing to integrate over missing data (na_action = \"error\")."
      else "they are dropped and the trapezoid bridges the gap linearly between the neighbouring finite observations."
    )
    if (na_action == "error") stop(msg, call. = FALSE)
    if (na_action == "warn") warning(msg, call. = FALSE)
  }
  t <- t[ok]; y <- y[ok]
  o <- order(t); t <- t[o]; y <- y[o]
  if (length(t) < 2L) {
    if (na_action == "warn")
      warning("Fewer than two finite observations; AUC is NA.", call. = FALSE)
    return(NA_real_)
  }
  sum(diff(t) * (utils::head(y, -1) + utils::tail(y, -1)) / 2)
}

# Resolve a declared disease-severity scale to its maximum. Relative AUDPC
# is only defined against the maximum of the measurement scale (e.g. 100 for
# percent severity, 1 for a proportion), never against the largest severity
# observed in a particular series: using the observed maximum inflates the
# relative AUDPC by severity_max / max(severity) (5x when severity peaks at
# 20 on a 0--100 scale) and makes series with different peaks incomparable.
# Returns NULL when no scale was declared.
.pheno_severity_max <- function(severity_max = NULL, severity_scale = NULL) {
  from_scale <- NULL
  if (!is.null(severity_scale)) {
    if (is.numeric(severity_scale) && length(severity_scale) == 1L) {
      from_scale <- as.numeric(severity_scale)
    } else if (is.character(severity_scale) && length(severity_scale) == 1L) {
      from_scale <- switch(tolower(severity_scale),
        percent = 100, percentage = 100, proportion = 1, fraction = 1,
        stop("severity_scale must be \"percent\", \"proportion\", or a single positive number (the scale maximum).",
             call. = FALSE))
    } else {
      stop("severity_scale must be \"percent\", \"proportion\", or a single positive number (the scale maximum).",
           call. = FALSE)
    }
  }
  if (!is.null(severity_max)) {
    if (!is.numeric(severity_max) || length(severity_max) != 1L ||
        !is.finite(severity_max) || severity_max <= 0)
      stop("severity_max must be a single positive finite number (the maximum of the severity scale).",
           call. = FALSE)
    severity_max <- as.numeric(severity_max)
    if (!is.null(from_scale) && from_scale != severity_max)
      stop("severity_max and severity_scale disagree; declare the severity scale only once.",
           call. = FALSE)
    return(severity_max)
  }
  if (!is.null(from_scale) && (!is.finite(from_scale) || from_scale <= 0))
    stop("The declared severity scale maximum must be positive and finite.", call. = FALSE)
  from_scale
}

.pheno_check_severity <- function(severity, severity_max) {
  y <- severity[is.finite(severity)]
  if (length(y) && any(y < 0))
    stop("severity must be non-negative; got negative severity values.", call. = FALSE)
  if (!is.null(severity_max) && length(y) && any(y > severity_max))
    stop(sprintf(
      "severity exceeds the declared scale maximum (max observed %g > severity_max %g); check whether severity is on a percent (0--100) or proportion (0--1) scale.",
      max(y), severity_max), call. = FALSE)
  invisible(TRUE)
}

.pheno_predict_growth <- function(fit, newtime) {
  if (inherits(fit, "smooth.spline")) return(stats::predict(fit, newtime)$y)
  as.numeric(stats::predict(fit, newdata = data.frame(time = newtime)))
}

.pheno_nls_start <- function(time, value, model) {
  ymin <- min(value, na.rm = TRUE); ymax <- max(value, na.rm = TRUE)
  mid <- stats::median(time, na.rm = TRUE); span <- diff(range(time, na.rm = TRUE)); if (!is.finite(span) || span == 0) span <- 1
  switch(model,
         exponential = list(a = max(ymin, .pheno_eps), b = log(max(ymax, .pheno_eps) / max(ymin, .pheno_eps)) / span),
         logistic = list(Asym = ymax * 1.05, xmid = mid, scal = span / 5),
         gompertz = list(Asym = ymax * 1.05, b = 5, k = 1 / max(span / 4, .pheno_eps)),
         richards = list(Asym = ymax * 1.05, xmid = mid, scal = span / 5, nu = 1))
}

#' Smooth a longitudinal phenotype trajectory
#'
#' @param x Numeric response, data frame, or `pheno_series`.
#' @param time Numeric time vector or time-column name.
#' @param value Value-column name when `x` is a data frame/series.
#' @param method `"loess"`, `"spline"`, or `"moving_average"`.
#' @param span LOESS span or moving-average proportion.
#' @param window Moving-average window size.
#' @return A data frame with raw and smoothed values.
#' @export
#' @examples
#' d <- subset(pheno_data("growth_series"), plant_id == "P01" & trait == "leaf_area")
#' pheno_smooth(d, "day", "value", method = "loess")
#' pheno_smooth(d, "day", "value", method = "spline")
#' pheno_smooth(d, "day", "value", method = "moving_average", window = 3)
pheno_smooth <- function(x, time = NULL, value = NULL,
                         method = c("loess", "spline", "moving_average"), span = 0.6, window = 3L) {
  method <- match.arg(method); z <- .pheno_xy(x, time, value); o <- order(z$time)
  t <- z$time[o]; y <- z$value[o]
  if (method == "loess") {
    fit <- stats::loess(y ~ t, span = span, na.action = stats::na.exclude, control = stats::loess.control(surface = "direct"))
    sm <- as.numeric(stats::predict(fit, newdata = data.frame(t = t)))
  } else if (method == "spline") {
    fit <- stats::smooth.spline(t, y); sm <- stats::predict(fit, t)$y
  } else {
    k <- as.integer(window); if (k < 1L) stop("window must be >= 1.", call. = FALSE)
    filt <- stats::filter(y, rep(1 / k, k), sides = 2); sm <- as.numeric(filt)
  }
  tibble::tibble(time = t, raw = y, smoothed = sm, method = method)
}

#' Fit a growth trajectory
#'
#' Supports transparent empirical models commonly used for plant growth. For
#' grouped `pheno_series` objects, one model is fitted per subject-trait series.
#'
#' @param x Data frame or `pheno_series`.
#' @param time Time-column name.
#' @param value Value-column name.
#' @param model Growth model: `linear`, `quadratic`, `exponential`, `logistic`,
#'   `gompertz`, `richards`, `spline`, or `gam`.
#' @param group Optional grouping columns. For `pheno_series`, subject and trait
#'   are used by default.
#' @param start Optional named starting values for nonlinear models.
#' @return A `pheno_growth` object containing fitted models and metadata.
#' @export
#' @references
#' Paine CET et al. (2012). Methods in Ecology and Evolution 3:245-256.
#' \doi{10.1111/j.2041-210X.2011.00155.x}.
#' @examples
#' d <- pheno_data("growth_series")
#' g1 <- pheno_growth(subset(d, plant_id == "P01" & trait == "leaf_area"),
#'   "day", "value", "logistic")
#' g2 <- pheno_growth(subset(d, plant_id == "P02" & trait == "leaf_area"),
#'   "day", "value", "gompertz")
#' g3 <- pheno_growth(subset(d, plant_id == "P03" & trait == "leaf_area"), "day", "value", "spline")
pheno_growth <- function(x, time = NULL, value = NULL,
                         model = c("logistic", "gompertz", "richards", "linear", "quadratic", "exponential", "spline", "gam"),
                         group = NULL, start = NULL) {
  model <- match.arg(model)
  if (inherits(x, "pheno_series")) {
    sp <- attr(x, "pheno_series_columns"); time <- time %||% sp$time; value <- value %||% sp$value
    group <- group %||% c(sp$id, sp$trait)
  }
  if (!is.data.frame(x)) stop("x must be a data frame or pheno_series.", call. = FALSE)
  if (is.null(time) || is.null(value)) stop("time and value columns are required.", call. = FALSE)
  if (is.null(group)) group <- character()
  keys <- if (length(group)) .pheno_interaction(x, group) else factor(rep("series", nrow(x)))
  fits <- lapply(split(seq_len(nrow(x)), keys), function(ii) {
    d <- data.frame(time = as.numeric(x[[time]][ii]), value = x[[value]][ii]); d <- d[is.finite(d$time) & is.finite(d$value), ]
    if (nrow(d) < 4L) return(structure(list(error = "fewer than four finite observations"), class = "pheno_growth_failure"))
    st <- start %||% .pheno_nls_start(d$time, d$value, model)
    tryCatch(switch(model,
      linear = stats::lm(value ~ time, data = d),
      quadratic = stats::lm(value ~ time + I(time^2), data = d),
      exponential = stats::nls(value ~ a * exp(b * time), data = d, start = st, control = stats::nls.control(warnOnly = TRUE)),
      logistic = stats::nls(value ~ Asym / (1 + exp((xmid - time) / scal)), data = d, start = st, control = stats::nls.control(warnOnly = TRUE)),
      gompertz = stats::nls(value ~ Asym * exp(-b * exp(-k * time)), data = d, start = st, control = stats::nls.control(warnOnly = TRUE)),
      richards = stats::nls(value ~ Asym / (1 + nu * exp((xmid - time) / scal))^(1/nu), data = d, start = st, control = stats::nls.control(warnOnly = TRUE)),
      spline = stats::smooth.spline(d$time, d$value),
      gam = {
        if (!requireNamespace("mgcv", quietly = TRUE)) stop("model='gam' requires optional package mgcv.")
        mgcv::gam(value ~ s(time, k = min(10L, max(4L, floor(nrow(d) / 2)))), data = d, method = "REML")
      }), error = function(e) structure(list(error = conditionMessage(e)), class = "pheno_growth_failure"))
  })
  meta <- if (length(group)) unique(x[c(group)]) else data.frame(series = "series")
  structure(list(fits = fits, model = model, time = time, value = value,
                 group = group, data = x, groups = names(fits), metadata = meta), class = "pheno_growth")
}

#' @rdname pheno-print-core
#' @export
print.pheno_growth <- function(x, ...) {
  ok <- !vapply(x$fits, inherits, logical(1), what = "pheno_growth_failure")
  cat("<pheno_growth>", x$model, "\n")
  cat("  fitted series:", sum(ok), "/", length(ok), "\n")
  invisible(x)
}

#' Extract interpretable dynamic traits from fitted growth curves
#'
#' @param fit A `pheno_growth` object.
#' @param grid_points Number of prediction points per fitted series.
#' @param levels Relative levels used for crossing times, normally 0.25, 0.50,
#'   and 0.75.
#' @return A tibble with minimum, maximum, AUC, maximum slope, inflection-time
#'   proxy and requested crossing times.
#' @export
#' @examples
#' d <- subset(pheno_data("growth_series"), trait == "leaf_area" & plant_id %in% c("P01","P02"))
#' pheno_growth_traits(pheno_growth(d, "day", "value", "logistic", group = "plant_id"))
#' gs <- pheno_growth(d, "day", "value", "spline", group = "plant_id")
#' pheno_growth_traits(gs, grid_points = 101)
#' gq <- pheno_growth(d, "day", "value", "quadratic", group = "plant_id")
#' pheno_growth_traits(gq, levels = c(.1, .5, .9))
pheno_growth_traits <- function(fit, grid_points = 201L, levels = c(0.25, 0.5, 0.75)) {
  if (!inherits(fit, "pheno_growth")) stop("fit must be a pheno_growth.", call. = FALSE)
  level_names <- paste0("t", format(round(100 * levels), trim = TRUE))
  rows <- lapply(seq_along(fit$fits), function(i) {
    f <- fit$fits[[i]]; nm <- names(fit$fits)[i]
    base <- data.frame(
      series = nm, status = if (inherits(f, "pheno_growth_failure")) "failed" else "ok",
      error = if (inherits(f, "pheno_growth_failure")) f$error else NA_character_,
      minimum = NA_real_, maximum = NA_real_, auc = NA_real_,
      max_growth_rate = NA_real_, time_max_growth = NA_real_,
      stringsAsFactors = FALSE
    )
    for (nn in level_names) base[[nn]] <- NA_real_
    if (inherits(f, "pheno_growth_failure")) return(base)
    idx <- if (length(fit$group)) which(.pheno_interaction(fit$data, fit$group) == nm) else seq_len(nrow(fit$data))
    t0 <- as.numeric(fit$data[[fit$time]][idx]); rg <- range(t0, na.rm = TRUE)
    grid <- seq(rg[1], rg[2], length.out = as.integer(grid_points))
    pred <- tryCatch(.pheno_predict_growth(f, grid), error = function(e) rep(NA_real_, length(grid)))
    if (!any(is.finite(pred))) {
      base$status <- "prediction_failed"; base$error <- "No finite predictions"; return(base)
    }
    dy <- c(NA_real_, diff(pred) / diff(grid))
    j <- if (all(!is.finite(dy))) NA_integer_ else which.max(replace(dy, !is.finite(dy), -Inf))
    mn <- min(pred, na.rm = TRUE); mx <- max(pred, na.rm = TRUE); amp <- mx - mn
    crossings <- vapply(levels, function(pp) {
      target <- mn + pp * amp; grid[which.min(abs(pred - target))]
    }, numeric(1))
    base$minimum <- mn; base$maximum <- mx; base$auc <- .pheno_auc_numeric(grid, pred)
    base$max_growth_rate <- if (is.na(j)) NA_real_ else dy[j]
    base$time_max_growth <- if (is.na(j)) NA_real_ else grid[j]
    for (k in seq_along(level_names)) base[[level_names[k]]] <- crossings[k]
    base
  })
  tibble::as_tibble(do.call(rbind, rows))
}

#' Calculate interval absolute growth rate
#' @param x Numeric response, data frame, or `pheno_series`.
#' @param time Time vector or column name.
#' @param value Value-column name when needed.
#' @return A tibble of interval growth rates.
#' @export
#' @examples
#' d <- subset(pheno_data("growth_series"), plant_id == "P01" & trait == "leaf_area")
#' pheno_agr(d, "day", "value")
#' pheno_agr(c(10, 14, 21), c(0, 2, 5))
#' tail(pheno_agr(d, "day", "value"), 3)
pheno_agr <- function(x, time = NULL, value = NULL) {
  z <- .pheno_xy(x, time, value); o <- order(z$time); t <- z$time[o]; y <- z$value[o]
  tibble::tibble(time_start = utils::head(t, -1), time_end = utils::tail(t, -1), agr = diff(y) / diff(t))
}

#' Calculate interval relative growth rate
#' @param x Numeric response, data frame, or `pheno_series`.
#' @param time Time vector or column name.
#' @param value Value-column name when needed.
#' @param offset Positive offset used when values are zero/non-positive.
#' @return A tibble of interval relative growth rates.
#' @export
#' @examples
#' d <- subset(pheno_data("growth_series"), plant_id == "P01" & trait == "leaf_area")
#' pheno_rgr(d, "day", "value")
#' pheno_rgr(c(10, 14, 21), c(0, 2, 5))
#' pheno_rgr(data.frame(day=0:3, value=c(.1,.2,.4,.8)), "day", "value", offset = 1e-6)
pheno_rgr <- function(x, time = NULL, value = NULL, offset = .pheno_eps) {
  z <- .pheno_xy(x, time, value); o <- order(z$time); t <- z$time[o]; y <- z$value[o]
  yy <- pmax(y, offset)
  tibble::tibble(time_start = utils::head(t, -1), time_end = utils::tail(t, -1), rgr = diff(log(yy)) / diff(t))
}

#' Integrate a phenotype trajectory with the trapezoidal rule
#'
#' @param x Numeric response, data frame, or `pheno_series`.
#' @param time Time vector or column name.
#' @param value Value-column name when needed.
#' @param from Optional lower integration bound.
#' @param to Optional upper integration bound.
#' @param standardized Divide AUC by the integration duration.
#' @param na_action How to handle non-finite time/value observations:
#'   `"warn"` (default) drops them with a warning and the trapezoid bridges
#'   the gap linearly between neighbouring finite observations; `"error"`
#'   refuses to integrate; `"omit"` drops them silently (explicit opt-in to
#'   the historical behaviour).
#' @return Numeric area under the curve.
#' @export
#' @references
#' Shaner G, Finney RE (1977). Phytopathology 67:1051-1056.
#' \doi{10.1094/Phyto-67-1051}.
#' @examples
#' d <- subset(pheno_data("disease_series"), plant_id == "D01")
#' pheno_auc(d, "day", "severity")
#' pheno_auc(d, "day", "severity", standardized = TRUE)
#' pheno_auc(d, "day", "severity", from = 7, to = 21)
pheno_auc <- function(x, time = NULL, value = NULL, from = NULL, to = NULL, standardized = FALSE,
                      na_action = c("warn", "error", "omit")) {
  na_action <- match.arg(na_action)
  z <- .pheno_xy(x, time, value); t <- z$time
  if (!is.numeric(z$value)) stop("value must be numeric.", call. = FALSE)
  y <- as.numeric(z$value)
  keep <- rep(TRUE, length(t))
  if (!is.null(from)) keep <- keep & is.finite(t) & t >= from
  if (!is.null(to)) keep <- keep & is.finite(t) & t <= to
  a <- .pheno_auc_numeric(t[keep], y[keep], na_action = na_action)
  if (isTRUE(standardized)) {
    tt <- t[keep]; tt <- tt[is.finite(tt) & is.finite(y[keep])]
    dur <- if (length(tt) >= 2L) diff(range(tt)) else 0
    a <- if (is.finite(a) && dur > 0) a / dur else NA_real_
  }
  a
}

#' Summarize longitudinal disease progress
#'
#' @param data Data frame containing disease observations.
#' @param time Time column.
#' @param severity Severity column.
#' @param group Optional grouping columns, typically plant, plot, treatment, or genotype.
#' @param onset_threshold Severity threshold used to define onset.
#' @param severity_max Maximum of the severity measurement scale (e.g. `100`
#'   for percent severity, `1` for a proportion). Required, directly or via
#'   `severity_scale`, for `relative_audpc` to be computed.
#' @param severity_scale Declared severity scale: `"percent"`,
#'   `"proportion"`, or a single positive number giving the scale maximum.
#' @param na_action How to handle non-finite time/severity observations:
#'   `"warn"` (default) drops them with one warning and bridges the gap
#'   linearly; `"error"` refuses; `"omit"` drops them silently.
#' @return A tibble with AUDPC, standardized AUDPC, relative AUDPC, maximum
#'   severity, onset and maximum slope.
#' @details
#' `standardized_audpc` is `audpc / duration`, i.e. the time-averaged
#' severity on the original severity scale. `relative_audpc` is
#' `audpc / (duration * severity_max)`, the fraction of the maximum possible
#' AUDPC, and is only computed when the severity scale is declared through
#' `severity_max` or `severity_scale`; otherwise it is `NA`. It is never
#' normalised by the largest severity observed in a series, which would
#' inflate it (by 5x for a series peaking at 20 on a 0--100 scale) and make
#' series incomparable.
#' @export
#' @examples
#' d <- pheno_data("disease_series")
#' pheno_disease_progress(d, "day", "severity", group = "plant_id")
#' pheno_disease_progress(
#'   d, "day", "severity", group = c("genotype", "plant_id"), onset_threshold = 10
#' )
#' pheno_disease_progress(subset(d, genotype == "G1"), "day", "severity", group = "plant_id")
#' pheno_disease_progress(d, "day", "severity", group = "plant_id", severity_scale = "percent")
pheno_disease_progress <- function(data, time, severity, group = NULL, onset_threshold = 5,
                                   severity_max = NULL, severity_scale = NULL,
                                   na_action = c("warn", "error", "omit")) {
  na_action <- match.arg(na_action)
  if (!is.data.frame(data)) stop("data must be a data frame.", call. = FALSE)
  smax <- .pheno_severity_max(severity_max, severity_scale)
  if (!is.numeric(data[[severity]])) stop("severity column must be numeric.", call. = FALSE)
  .pheno_check_severity(as.numeric(data[[severity]]), smax)
  keys <- if (length(group)) .pheno_interaction(data, group) else factor(rep("series", nrow(data)))
  n_bad_total <- 0L
  rows <- lapply(split(seq_len(nrow(data)), keys), function(ii) {
    t <- as.numeric(data[[time]][ii]); y <- as.numeric(data[[severity]][ii])
    ok <- is.finite(t) & is.finite(y)
    n_bad_total <<- n_bad_total + sum(!ok)
    t <- t[ok]; y <- y[ok]; o <- order(t); t <- t[o]; y <- y[o]
    audpc <- .pheno_auc_numeric(t, y, na_action = "omit")
    duration <- if (length(t) >= 2L) diff(range(t)) else NA_real_
    slope <- if (length(t) > 1L) diff(y) / diff(t) else NA_real_
    onset <- if (length(y) && any(y >= onset_threshold)) t[which(y >= onset_threshold)[1]] else NA_real_
    data.frame(
      audpc = audpc,
      standardized_audpc = if (is.finite(audpc) && is.finite(duration) && duration > 0) audpc / duration else NA_real_,
      relative_audpc = if (!is.null(smax) && is.finite(audpc) && is.finite(duration) && duration > 0)
        audpc / (duration * smax) else NA_real_,
      max_severity = if (length(y)) max(y) else NA_real_, onset = onset,
      max_rate = if (all(!is.finite(slope))) NA_real_ else max(slope[is.finite(slope)]))
  })
  if (n_bad_total > 0L) {
    msg <- sprintf(
      "%d non-finite time/severity observation(s) cannot enter the AUDPC; %s",
      n_bad_total,
      if (na_action == "error") "refusing to integrate over missing data (na_action = \"error\")."
      else "they are dropped and the trapezoid bridges each gap linearly between neighbouring finite observations.")
    if (na_action == "error") stop(msg, call. = FALSE)
    if (na_action == "warn") warning(msg, call. = FALSE)
  }
  ans <- do.call(rbind, rows); ans$series <- rownames(ans); rownames(ans) <- NULL
  if (na_action == "warn" && any(!is.finite(ans$audpc)))
    warning("At least one series has fewer than two finite observations; its AUDPC is NA.",
            call. = FALSE)
  tibble::as_tibble(ans[c("series", setdiff(names(ans), "series"))])
}

#' Derive senescence timing and rate from a declining phenotype
#' @param x Numeric response, data frame, or `pheno_series`.
#' @param time Time vector or column name.
#' @param value Value-column name when needed.
#' @param onset_fraction Fractional decline from the post-peak range defining onset.
#' @return A one-row tibble with peak, onset, t50 and maximum decline rate.
#' @export
#' @examples
#' d <- subset(pheno_data("growth_series"), plant_id == "P01" & trait == "green_fraction")
#' pheno_senescence(d, "day", "value")
#' pheno_senescence(d, "day", "value", onset_fraction = .15)
#' pheno_senescence(c(1,.95,.8,.5,.2), 0:4)
pheno_senescence <- function(x, time = NULL, value = NULL, onset_fraction = 0.10) {
  z <- .pheno_xy(x, time, value); o <- order(z$time); t <- z$time[o]; y <- z$value[o]
  pk <- which.max(y); tp <- t[pk]; yp <- y[pk]; yy <- y[pk:length(y)]; tt <- t[pk:length(t)]
  ymin <- min(yy, na.rm = TRUE); amp <- yp - ymin
  onset_target <- yp - onset_fraction * amp; t50_target <- yp - .5 * amp
  onset <- tt[which.min(abs(yy - onset_target))]; t50 <- tt[which.min(abs(yy - t50_target))]
  dr <- if (length(tt) > 1L) diff(yy) / diff(tt) else NA_real_
  tibble::tibble(peak_time = tp, peak_value = yp, senescence_onset = onset, t50_senescence = t50,
                 max_decline_rate = if (all(!is.finite(dr))) NA_real_ else min(dr, na.rm = TRUE))
}

#' Derive simple phenological landmarks from a continuous trajectory
#' @param x Numeric response, data frame, or `pheno_series`.
#' @param time Time vector or column name.
#' @param value Value-column name when needed.
#' @param levels Relative rising-phase thresholds.
#' @return A tibble of threshold times, peak time and optional senescence onset.
#' @export
#' @examples
#' d <- subset(pheno_data("growth_series"), plant_id == "P01" & trait == "leaf_area")
#' pheno_phenology(d, "day", "value")
#' pheno_phenology(d, "day", "value", levels = c(.2,.5,.8))
#' pheno_phenology(c(1,2,5,9,12,11,8), 0:6)
pheno_phenology <- function(x, time = NULL, value = NULL, levels = c(.1,.5,.9)) {
  z <- .pheno_xy(x, time, value); o <- order(z$time); t <- z$time[o]; y <- z$value[o]
  pk <- which.max(y); rise_t <- t[seq_len(pk)]; rise_y <- y[seq_len(pk)]
  mn <- min(rise_y, na.rm = TRUE); mx <- max(rise_y, na.rm = TRUE); amp <- mx - mn
  vals <- vapply(levels, function(p) rise_t[which.min(abs(rise_y - (mn + p * amp)))], numeric(1))
  out <- data.frame(peak_time = t[pk], peak_value = y[pk])
  for (i in seq_along(levels)) out[[paste0("rise_t", round(100*levels[i]))]] <- vals[i]
  tibble::as_tibble(out)
}

#' Detect a dominant temporal changepoint
#'
#' Native methods search for the single split minimizing within-segment SSE.
#' Optional `method = "pelt"` delegates to the `changepoint` package.
#'
#' @param x Numeric response, data frame, or `pheno_series`.
#' @param time Time vector or column name.
#' @param value Value-column name when needed.
#' @param method `"mean"`, `"slope"`, or optional `"pelt"`.
#' @param min_segment Minimum observations on each side of a native split.
#' @return A tibble describing detected changepoints.
#' @export
#' @references
#' Killick R, Fearnhead P, Eckley IA (2012). JASA 107:1590-1598.
#' \doi{10.1080/01621459.2012.737745}.
#' @examples
#' y <- c(1,1.1,1.2,1.3,3,3.1,3.2,3.3); pheno_changepoints(y, 1:8)
#' pheno_changepoints(c(1,2,3,4,8,12,16,20), 1:8, method = "slope")
#' pheno_changepoints(data.frame(day=1:10, value=c(rep(2,5),rep(5,5))), "day", "value")
pheno_changepoints <- function(x, time = NULL, value = NULL, method = c("mean", "slope", "pelt"), min_segment = 3L) {
  method <- match.arg(method); z <- .pheno_xy(x, time, value); o <- order(z$time); t <- z$time[o]; y <- z$value[o]
  if (method == "pelt") {
    if (!requireNamespace("changepoint", quietly = TRUE)) stop("method='pelt' requires optional package changepoint.", call. = FALSE)
    cp <- changepoint::cpt.mean(y, method = "PELT"); idx <- changepoint::cpts(cp)
    return(tibble::tibble(index = idx, time = t[idx], method = "pelt"))
  }
  n <- length(y); cand <- seq.int(min_segment, n - min_segment)
  if (!length(cand)) stop("Not enough observations for requested min_segment.", call. = FALSE)
  score <- vapply(cand, function(k) {
    if (method == "mean") {
      sum((y[1:k] - mean(y[1:k]))^2) + sum((y[(k+1):n] - mean(y[(k+1):n]))^2)
    } else {
      f1 <- stats::lm(y[1:k] ~ t[1:k]); f2 <- stats::lm(y[(k+1):n] ~ t[(k+1):n]); sum(stats::residuals(f1)^2) + sum(stats::residuals(f2)^2)
    }
  }, numeric(1))
  j <- which.min(score); k <- cand[j]
  tibble::tibble(index = k, time = t[k], score = score[j], method = method)
}
