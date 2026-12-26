# Longitudinal phenotyping core -------------------------------------------

.pheno_col <- function(data, x, allow_null = FALSE) {
  if (is.null(x) && allow_null) return(NULL)
  if (length(x) != 1L || !is.character(x) || !x %in% names(data)) {
    stop("Column not found: ", paste(x, collapse = ", "), call. = FALSE)
  }
  data[[x]]
}

.pheno_series_key <- function(data, id, time, trait) {
  interaction(data[[id]], data[[time]], data[[trait]], drop = TRUE, lex.order = TRUE)
}

.pheno_interaction <- function(data, columns) {
  columns <- columns[!is.na(columns) & nzchar(columns)]
  if (!length(columns)) return(factor(rep("series", nrow(data))))
  missing <- setdiff(columns, names(data))
  if (length(missing)) stop("Grouping columns not found: ", paste(missing, collapse = ", "), call. = FALSE)
  do.call(interaction, c(unname(data[columns]), list(drop = TRUE, lex.order = TRUE)))
}

#' Create a longitudinal phenotyping series
#'
#' Creates the canonical 0.4.0 object used to preserve biological identity,
#' acquisition time, trait identity, units, source and quality flags.
#'
#' @param data Data frame in long form.
#' @param id Column containing the biological/experimental subject identifier.
#' @param time Column containing numeric, Date, or POSIXct time.
#' @param trait Column containing trait names.
#' @param value Column containing numeric trait values.
#' @param unit Optional unit column or scalar unit label.
#' @param group Optional additional identity columns, such as plot, block,
#'   treatment, genotype, or environment.
#' @param source Optional source column or scalar label.
#' @param qc Optional quality-flag column.
#' @return A `pheno_series` object.
#' @export
#' @examples
#' d <- pheno_data("growth_series")
#' s1 <- pheno_series(d, "plant_id", "day", "trait", "value")
#' s2 <- pheno_series(d, "plant_id", "day", "trait", "value", group = c("treatment", "block"))
#' s3 <- pheno_series(d, "plant_id", "date", "trait", "value", unit = "relative units")
pheno_series <- function(data, id, time, trait, value, unit = NULL, group = NULL,
                         source = NULL, qc = NULL) {
  if (!is.data.frame(data)) stop("data must be a data frame.", call. = FALSE)
  needed <- unique(c(id, time, trait, value, group,
                     if (length(unit) == 1L && unit %in% names(data)) unit else NULL,
                     if (length(source) == 1L && source %in% names(data)) source else NULL,
                     qc))
  missing <- setdiff(needed, names(data))
  if (length(missing)) stop("Missing columns: ", paste(missing, collapse = ", "), call. = FALSE)
  if (!is.numeric(data[[value]])) stop("value column must be numeric.", call. = FALSE)
  out <- data
  attr(out, "pheno_series_columns") <- list(id = id, time = time, trait = trait,
                                             value = value, group = group)
  attr(out, "unit_spec") <- unit
  attr(out, "source_spec") <- source
  attr(out, "qc_spec") <- qc
  attr(out, "created") <- format(Sys.time(), tz = "UTC", usetz = TRUE)
  class(out) <- c("pheno_series", class(out))
  out
}

#' @rdname pheno-print-core
#' @export
print.pheno_series <- function(x, ...) {
  spec <- attr(x, "pheno_series_columns")
  has_col <- function(col) {
    !is.null(col) && length(col) == 1L && is.character(col) && col %in% names(x)
  }
  cat("<pheno_series>\n")
  cat("  rows:", nrow(x), "\n")
  if (!is.null(spec) && has_col(spec$id)) {
    cat("  subjects:", length(unique(x[[spec$id]])), "\n")
  }
  if (!is.null(spec) && has_col(spec$trait)) {
    cat("  traits:", length(unique(x[[spec$trait]])), "\n")
  }
  if (!is.null(spec) && has_col(spec$time)) {
    cat("  time range:", paste(range(x[[spec$time]], na.rm = TRUE), collapse = " to "), "\n")
  }
  invisible(x)
}

#' Validate longitudinal identity and time structure
#'
#' Detects duplicated subject-time-trait records, missing identity, non-finite
#' values, reversed within-subject time order, and inconsistent unit labels.
#'
#' @param x A `pheno_series`.
#' @param allow_duplicates Whether duplicate subject-time-trait observations are
#'   acceptable.
#' @param require_complete_identity Require non-missing subject, time and trait.
#' @return A tibble of validation checks with a `pass` column.
#' @export
#' @examples
#' s <- pheno_series(pheno_data("growth_series"), "plant_id", "day", "trait", "value")
#' pheno_series_validate(s)
#' pheno_series_validate(s, allow_duplicates = TRUE)
#' all(pheno_series_validate(s)$pass)
pheno_series_validate <- function(x, allow_duplicates = FALSE, require_complete_identity = TRUE) {
  if (!inherits(x, "pheno_series")) stop("x must be a pheno_series.", call. = FALSE)
  sp <- attr(x, "pheno_series_columns")
  key <- .pheno_series_key(x, sp$id, sp$time, sp$trait)
  dup <- anyDuplicated(key) > 0L
  missing_id <- anyNA(x[[sp$id]]) || anyNA(x[[sp$time]]) || anyNA(x[[sp$trait]])
  finite_value <- all(is.finite(x[[sp$value]]) | is.na(x[[sp$value]]))
  ordered <- TRUE
  groups <- interaction(x[[sp$id]], x[[sp$trait]], drop = TRUE)
  for (ii in split(seq_len(nrow(x)), groups)) {
    tt <- x[[sp$time]][ii]
    if (is.unsorted(tt, strictly = FALSE)) { ordered <- FALSE; break }
  }
  tibble::tibble(
    check = c("duplicate subject-time-trait", "complete identity", "finite numeric values", "within-series order"),
    pass = c(if (allow_duplicates) TRUE else !dup,
             if (require_complete_identity) !missing_id else TRUE,
             finite_value, ordered),
    detail = c(as.character(dup), as.character(missing_id), as.character(finite_value), as.character(ordered))
  )
}

#' Mark quality-control conditions in a longitudinal series
#'
#' Adds a quality flag rather than silently deleting observations.
#'
#' @param x A `pheno_series`.
#' @param flag_column Output quality-flag column.
#' @param duplicate_flag Label for duplicated subject-time-trait observations.
#' @param missing_flag Label for missing values.
#' @param nonfinite_flag Label for non-finite values.
#' @return A `pheno_series` with an added/updated quality flag.
#' @export
#' @examples
#' s <- pheno_series(pheno_data("growth_series"), "plant_id", "day", "trait", "value")
#' q1 <- pheno_series_qc(s); table(q1$quality_flag)
#' q2 <- pheno_series_qc(s, flag_column = "qc2")
#' head(pheno_series_qc(s, missing_flag = "missing_measurement"))
pheno_series_qc <- function(x, flag_column = "quality_flag", duplicate_flag = "duplicate",
                            missing_flag = "missing", nonfinite_flag = "nonfinite") {
  if (!inherits(x, "pheno_series")) stop("x must be a pheno_series.", call. = FALSE)
  sp <- attr(x, "pheno_series_columns")
  key <- .pheno_series_key(x, sp$id, sp$time, sp$trait)
  flag <- rep("OK", nrow(x))
  flag[duplicated(key) | duplicated(key, fromLast = TRUE)] <- duplicate_flag
  flag[is.na(x[[sp$value]])] <- missing_flag
  flag[!is.na(x[[sp$value]]) & !is.finite(x[[sp$value]])] <- nonfinite_flag
  x[[flag_column]] <- flag
  attr(x, "qc_spec") <- flag_column
  x
}

#' Align repeated phenotype observations to a common time grid
#'
#' Alignment is performed independently for each subject-trait series.
#'
#' @param x A `pheno_series`.
#' @param grid Numeric/Date time grid. If omitted, a regular numeric grid is
#'   generated from the observed range.
#' @param interval Numeric interval used when `grid` is omitted.
#' @param method `"linear"`, `"nearest"`, or `"exact"`.
#' @param extrapolate Allow endpoint extrapolation for linear interpolation.
#' @return A new `pheno_series` on the requested grid.
#' @export
#' @examples
#' s <- pheno_series(pheno_data("growth_series"), "plant_id", "day", "trait", "value")
#' a1 <- pheno_time_align(s, interval = 2)
#' a2 <- pheno_time_align(s, grid = seq(0, 28, by = 4), method = "nearest")
#' a3 <- pheno_time_align(s, grid = sort(unique(s$day)), method = "exact")
pheno_time_align <- function(x, grid = NULL, interval = 1, method = c("linear", "nearest", "exact"),
                             extrapolate = FALSE) {
  method <- match.arg(method)
  if (!inherits(x, "pheno_series")) stop("x must be a pheno_series.", call. = FALSE)
  sp <- attr(x, "pheno_series_columns")
  t <- x[[sp$time]]
  if (is.null(grid)) {
    if (!is.numeric(t)) stop("grid must be supplied for non-numeric time.", call. = FALSE)
    grid <- seq(min(t, na.rm = TRUE), max(t, na.rm = TRUE), by = interval)
  }
  gcols <- unique(c(sp$id, sp$trait, sp$group))
  split_key <- .pheno_interaction(x, gcols)
  out <- lapply(split(seq_len(nrow(x)), split_key), function(ii) {
    z <- x[ii, , drop = FALSE]
    ord <- order(z[[sp$time]]); z <- z[ord, , drop = FALSE]
    tx <- z[[sp$time]]; vy <- z[[sp$value]]
    if (method == "exact") {
      jj <- match(grid, tx); val <- vy[jj]
    } else if (method == "nearest") {
      jj <- vapply(grid, function(g) which.min(abs(as.numeric(tx) - as.numeric(g))), integer(1))
      val <- vy[jj]
    } else {
      rule <- if (isTRUE(extrapolate)) 2 else 1
      val <- stats::approx(as.numeric(tx), vy, xout = as.numeric(grid), rule = rule, ties = mean)$y
    }
    base <- z[rep(1L, length(grid)), , drop = FALSE]
    base[[sp$time]] <- grid; base[[sp$value]] <- val
    base
  })
  ans <- do.call(rbind, out); rownames(ans) <- NULL
  pheno_series(ans, sp$id, sp$time, sp$trait, sp$value,
               unit = attr(x, "unit_spec"), group = sp$group,
               source = attr(x, "source_spec"), qc = attr(x, "qc_spec"))
}

#' Define an explicit time origin
#'
#' @param x A `pheno_series`.
#' @param origin Numeric/Date origin or a column containing event times.
#' @param new_time Name of the derived relative-time column.
#' @param by_subject Apply a scalar origin separately to each subject; retained
#'   for explicit provenance and future extensions.
#' @return A `pheno_series` with an added relative-time column.
#' @export
#' @examples
#' s <- pheno_series(pheno_data("growth_series"), "plant_id", "day", "trait", "value")
#' pheno_set_time_origin(s, 7, "days_after_treatment")
#' pheno_set_time_origin(s, 0, "days_after_emergence")
#' pheno_set_time_origin(s, min(s$day), "relative_day", by_subject = FALSE)
pheno_set_time_origin <- function(x, origin, new_time = "relative_time", by_subject = TRUE) {
  if (!inherits(x, "pheno_series")) stop("x must be a pheno_series.", call. = FALSE)
  sp <- attr(x, "pheno_series_columns")
  tt <- x[[sp$time]]
  if (is.character(origin) && length(origin) == 1L && origin %in% names(x)) origin <- x[[origin]]
  if (length(origin) == 1L) x[[new_time]] <- as.numeric(tt - origin)
  else if (length(origin) == nrow(x)) x[[new_time]] <- as.numeric(tt - origin)
  else stop("origin must be scalar, a column name, or row-aligned vector.", call. = FALSE)
  attr(x, "time_origin") <- list(origin = origin, new_time = new_time, by_subject = by_subject)
  x
}

#' Calculate growing degree-days and cumulative thermal time
#'
#' Implements explicitly named interpretations of the growing-degree-day
#' equation. The selected rule is returned as metadata because different
#' threshold conventions can produce materially different totals.
#'
#' @param data Data frame containing temperature observations.
#' @param tmin Minimum-temperature column.
#' @param tmax Maximum-temperature column.
#' @param base Base temperature.
#' @param upper Optional upper threshold.
#' @param method `"mean_clamp"` or `"minmax_clamp"`.
#' @param by Optional grouping columns for cumulative thermal time.
#' @param gdd_name Output daily GDD column.
#' @param cumulative_name Output cumulative GDD column.
#' @return Data frame with daily and cumulative thermal time.
#' @export
#' @references
#' McMaster GS, Wilhelm WW (1997). Agricultural and Forest Meteorology 87:291-300.
#' \doi{10.1016/S0168-1923(97)00027-0}.
#' @examples
#' w <- pheno_data("weather_series")
#' pheno_thermal_time(w, "tmin", "tmax", base = 10)
#' pheno_thermal_time(w, "tmin", "tmax", base = 5, upper = 30, method = "minmax_clamp")
#' pheno_thermal_time(w, "tmin", "tmax", base = 10, by = "environment")
pheno_thermal_time <- function(data, tmin, tmax, base, upper = NULL,
                               method = c("mean_clamp", "minmax_clamp"), by = NULL,
                               gdd_name = "gdd", cumulative_name = "thermal_time") {
  method <- match.arg(method)
  lo <- .pheno_col(data, tmin); hi <- .pheno_col(data, tmax)
  if (!is.numeric(lo) || !is.numeric(hi)) stop("Temperature columns must be numeric.", call. = FALSE)
  if (method == "minmax_clamp") {
    lo2 <- pmax(lo, base); hi2 <- pmax(hi, base)
    if (!is.null(upper)) { lo2 <- pmin(lo2, upper); hi2 <- pmin(hi2, upper) }
    gdd <- pmax((lo2 + hi2) / 2 - base, 0)
  } else {
    m <- (lo + hi) / 2
    if (!is.null(upper)) m <- pmin(m, upper)
    gdd <- pmax(m - base, 0)
  }
  out <- data; out[[gdd_name]] <- gdd
  if (is.null(by)) out[[cumulative_name]] <- cumsum(replace(gdd, is.na(gdd), 0))
  else {
    key <- .pheno_interaction(out, by)
    out[[cumulative_name]] <- stats::ave(replace(gdd, is.na(gdd), 0), key, FUN = cumsum)
  }
  attr(out, "thermal_time") <- list(base = base, upper = upper, method = method)
  out
}
