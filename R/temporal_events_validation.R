# Events, stress response, derivatives and temporal validation -------------

#' Create an experimental event table
#'
#' @param event Event name or vector of event names.
#' @param time Event time(s).
#' @param id Optional subject/plot/environment identifier.
#' @param type Optional event type.
#' @param metadata Optional data frame or named list of event metadata.
#' @return A `pheno_events` data frame.
#' @export
#' @examples
#' pheno_event("irrigation_stop",14)
#' pheno_event(c("stress_start","rewatering"),c(14,24),type=c("stress","recovery"))
#' pheno_event("inoculation",7,id="plot_A",metadata=list(pathogen="demo"))
pheno_event <- function(event,time,id=NULL,type=NULL,metadata=NULL) {
  n<-max(length(event),length(time),length(id %||% NA),length(type %||% NA));out<-data.frame(event=rep(event,length.out=n),time=rep(time,length.out=n),id=rep(id %||% NA_character_,length.out=n),type=rep(type %||% NA_character_,length.out=n),stringsAsFactors=FALSE)
  if(!is.null(metadata)){if(is.list(metadata)&&!is.data.frame(metadata))for(nm in names(metadata))out[[nm]]<-rep(metadata[[nm]],length.out=n) else if(is.data.frame(metadata)&&nrow(metadata)==n)out<-cbind(out,metadata) else stop("metadata must be a named list or row-aligned data frame.",call.=FALSE)}
  class(out)<-c("pheno_events",class(out));out
}

#' Quantify a phenotype response around an experimental event
#'
#' @param data Long-form data frame.
#' @param time Time column.
#' @param value Response column.
#' @param event_time Event time.
#' @param group Optional grouping columns.
#' @param pre Width of baseline period before event.
#' @param post Width of post-event period.
#' @return A tibble with baseline, response magnitude, extreme time and recovery.
#' @export
#' @examples
#' d <- pheno_data("drought_recovery")
#' pheno_event_response(d,"day","canopy_cover",14,group="plant_id",pre=7,post=14)
#' pheno_event_response(d,"day","green_fraction",14,group=c("treatment","plant_id"))
#' pheno_event_response(subset(d,treatment=="stress"),"day","canopy_cover",14,group="plant_id")
pheno_event_response <- function(data,time,value,event_time,group=NULL,pre=7,post=14) {
  key<-if(length(group)).pheno_interaction(data, group) else factor(rep("series",nrow(data)));rows<-lapply(split(seq_len(nrow(data)),key),function(ii){t<-as.numeric(data[[time]][ii]);y<-data[[value]][ii];base<-y[t<event_time&t>=event_time-pre];aft<-which(t>=event_time&t<=event_time+post);b<-mean(base,na.rm=TRUE);if(!length(aft))return(data.frame(baseline=b,response=NA,extreme_time=NA,recovery=NA));ya<-y[aft];ta<-t[aft];j<-which.max(abs(ya-b));ext<-ya[j];rec<-utils::tail(ya[is.finite(ya)],1);data.frame(baseline=b,response=ext-b,extreme_time=ta[j],extreme_value=ext,recovery=rec-b)})
  out<-do.call(rbind,rows);out$series<-rownames(out);rownames(out)<-NULL;tibble::as_tibble(out[c("series",setdiff(names(out),"series"))])
}

#' Derive stress and recovery traits
#'
#' @param data Long-form data frame.
#' @param time Time column.
#' @param value Response column.
#' @param stress_start Start of stress.
#' @param recovery_start Start of recovery/rewatering.
#' @param group Optional grouping columns.
#' @return A tibble with baseline, stress minimum/maximum deviation, recovery
#'   fraction and resilience index.
#' @export
#' @examples
#' d <- pheno_data("drought_recovery")
#' pheno_stress_response(d,"day","canopy_cover",14,24,group="plant_id")
#' pheno_stress_response(d,"day","green_fraction",14,24,group=c("treatment","plant_id"))
#' pheno_stress_response(subset(d,treatment=="stress"),"day","canopy_cover",14,24,group="plant_id")
pheno_stress_response <- function(data,time,value,stress_start,recovery_start,group=NULL) {
  key<-if(length(group)).pheno_interaction(data, group) else factor(rep("series",nrow(data)));rows<-lapply(split(seq_len(nrow(data)),key),function(ii){t<-as.numeric(data[[time]][ii]);y<-data[[value]][ii];baseline<-mean(y[t<stress_start],na.rm=TRUE);stress<-y[t>=stress_start&t<recovery_start];rec_t<-t[t>=recovery_start];rec_y<-y[t>=recovery_start];if(!length(stress)||!length(rec_y))return(data.frame(baseline=baseline,stress_extreme=NA,response=NA,recovery_fraction=NA,resilience=NA));j<-which.max(abs(stress-baseline));ext<-stress[j];response<-ext-baseline;final<-utils::tail(rec_y[is.finite(rec_y)],1);den<-baseline-ext;rf<-if(abs(den)<.pheno_eps)NA_real_ else (final-ext)/den;auc_loss<-if(length(rec_t)>1).pheno_auc_numeric(rec_t,pmax(baseline-rec_y,0)) else NA_real_;duration<-if(length(rec_t)>1)diff(range(rec_t)) else NA_real_;res<-if(is.finite(auc_loss)&&is.finite(duration)&&abs(baseline)>.pheno_eps)1-auc_loss/(duration*abs(baseline)) else NA_real_;data.frame(baseline=baseline,stress_extreme=ext,response=response,recovery_fraction=rf,resilience=res)})
  out<-do.call(rbind,rows);out$series<-rownames(out);rownames(out)<-NULL;tibble::as_tibble(out[c("series",setdiff(names(out),"series"))])
}

#' Estimate first or second temporal derivatives
#'
#' @param x Numeric response, data frame, or `pheno_series`.
#' @param time Time vector or column name.
#' @param value Value-column name when needed.
#' @param order Derivative order, 1 or 2.
#' @param smooth Optional smoothing method (`"none"`, `"loess"`, or `"spline"`).
#' @return A tibble with time, processed value and derivative.
#' @export
#' @references
#' Savitzky A, Golay MJE (1964). Analytical Chemistry 36:1627-1639.
#' \doi{10.1021/ac60214a047}.
#' @examples
#' d <- subset(pheno_data("growth_series"),plant_id=="P01"&trait=="leaf_area")
#' pheno_derivative(d,"day","value")
#' pheno_derivative(d,"day","value",smooth="spline")
#' pheno_derivative(d,"day","value",order=2,smooth="loess")
pheno_derivative <- function(x,time=NULL,value=NULL,order=1L,smooth=c("none","loess","spline")) {
  smooth<-match.arg(smooth);z<-.pheno_xy(x,time,value);o<-order(z$time);t<-z$time[o];y<-z$value[o];if(smooth!="none"){sm<-pheno_smooth(y,t,method=smooth);y<-sm$smoothed}
  deriv_once<-function(tt,yy){n<-length(yy);d<-rep(NA_real_,n);if(n>=2){d[1]<-(yy[2]-yy[1])/(tt[2]-tt[1]);d[n]<-(yy[n]-yy[n-1])/(tt[n]-tt[n-1]);if(n>2)for(i in 2:(n-1))d[i]<-(yy[i+1]-yy[i-1])/(tt[i+1]-tt[i-1])};d};d<-deriv_once(t,y);if(as.integer(order)==2L)d<-deriv_once(t,d) else if(as.integer(order)!=1L)stop("order must be 1 or 2.",call.=FALSE);tibble::tibble(time=t,value=y,derivative=d,order=as.integer(order),smoothing=smooth)
}

#' Bootstrap a longitudinal statistic by biological subject
#'
#' Resamples whole subjects (clusters) with replacement, so within-subject
#' dependence over time is preserved. Optionally resamples within strata
#' (for example treatment groups), which keeps every stratum represented in
#' every replicate; without `strata`, a small group can vanish from a
#' replicate and a group contrast then returns `NA` for that replicate.
#'
#' Intervals are percentile (default), basic (pivotal), or BCa
#' (bias-corrected and accelerated, with a leave-one-subject-out jackknife
#' for the acceleration). With few subjects all three can undercover --
#' percentile intervals in particular are known to fall below nominal
#' coverage with small numbers of clusters -- so the function warns when
#' there are fewer than 20 subjects, or fewer than 10 subjects in any
#' stratum, and the interval should then be read as approximate. If BCa
#' cannot be computed for a statistic (for example all replicates on one
#' side of the estimate, or a degenerate jackknife), that statistic falls
#' back to the percentile interval, with a warning and `method_used`
#' recording the fallback.
#'
#' Replicates in which `statistic` errors or returns `NA`/non-finite values
#' are kept as `NA`, counted in `R_effective`/`R_failed`, and reported with a
#' warning instead of being dropped silently; intervals use the effective
#' replicates only. `mcse` is the Monte Carlo standard error of the
#' bootstrap mean, `se / sqrt(R_effective)`, and gauges simulation noise at
#' the chosen `R`.
#'
#' The caller's random-number state is preserved: `seed` makes the
#' replicates reproducible without destroying `.Random.seed` in the global
#' environment. Use `seed = NULL` to draw from the current RNG stream (which
#' then advances as usual).
#'
#' @param data Long-form data frame.
#' @param subject Subject/plot identifier column to resample as whole
#'   clusters. Must not contain `NA`.
#' @param statistic Function receiving a bootstrapped data frame and returning
#'   a numeric vector of fixed length. In bootstrapped data the subject
#'   column is character, with resampled copies suffixed `_boot<i>` so copies
#'   of the same subject stay distinct.
#' @param R Number of bootstrap replicates; a single positive integer.
#' @param seed Random seed, or `NULL` to use the current RNG stream.
#' @param level Confidence level, a single number in (0, 1).
#' @param method Interval method: `"percentile"`, `"bca"`, or `"basic"`.
#' @param strata Optional stratification: a column name in `data` or a vector
#'   of length `nrow(data)`. Must be constant within subject, with at least
#'   two subjects per stratum; subjects are then resampled within strata so
#'   stratum sizes are preserved in every replicate.
#' @return A list with `estimate`, `replicates` (R x statistic matrix),
#'   `interval` (tibble with statistic, lower, upper, level, method,
#'   method_used, estimate, bootstrap `se`, `mcse`, `R`, `R_effective`, and
#'   `R_failed`), plus `level`, `method`, `n_subjects`, `strata_sizes`
#'   (or `NULL`), and `seed`.
#' @export
#' @references
#' Efron B, Tibshirani RJ (1993). *An Introduction to the Bootstrap*.
#' Chapman and Hall. (Percentile, basic, and BCa intervals; cluster
#' resampling.)
#' @examples
#' d <- subset(pheno_data("growth_series"),trait=="leaf_area")
#' stat <- function(z) c(mean=mean(z$value),max=max(z$value))
#' pheno_time_bootstrap(d,"plant_id",stat,R=20,seed=1)
#' stat_auc <- function(z) {
#'   day_mean <- stats::aggregate(value ~ day, z, mean)
#'   c(auc = pheno_auc(day_mean, "day", "value"))
#' }
#' pheno_time_bootstrap(d, "plant_id", stat_auc, R = 10)
#' pheno_time_bootstrap(d,"plant_id",function(z)c(n=nrow(z)),R=5)
pheno_time_bootstrap <- function(data, subject, statistic, R = 200L, seed = 123,
                                 level = 0.95,
                                 method = c("percentile", "bca", "basic"),
                                 strata = NULL) {
  method <- match.arg(method)
  if (!is.data.frame(data) || !nrow(data)) {
    stop("data must be a non-empty data frame.", call. = FALSE)
  }
  if (!is.character(subject) || length(subject) != 1L || !nzchar(subject) ||
      !subject %in% names(data)) {
    stop("subject must be the name of a column in data.", call. = FALSE)
  }
  if (!is.function(statistic)) stop("statistic must be a function.", call. = FALSE)
  if (!is.numeric(R) || length(R) != 1L || !is.finite(R) || R < 1 ||
      R != round(R)) {
    stop("R must be a single positive integer.", call. = FALSE)
  }
  R <- as.integer(R)
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1) {
    stop("level must be a single number in (0, 1).", call. = FALSE)
  }
  if (!is.null(seed) &&
      (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed))) {
    stop("seed must be NULL or a single finite number.", call. = FALSE)
  }
  subject_values <- data[[subject]]
  if (anyNA(subject_values)) {
    stop("subject column must not contain NA.", call. = FALSE)
  }
  subject_chr <- as.character(subject_values)
  ids <- unique(subject_chr)
  if (length(ids) < 2L) stop("At least two subjects are required.", call. = FALSE)
  rows_by_subject <- split(seq_len(nrow(data)),
                           factor(subject_chr, levels = ids))

  # Strata: one value per subject, resampled within.
  strata_of_subject <- NULL
  strata_sizes <- NULL
  if (!is.null(strata)) {
    strata_values <- if (is.character(strata) && length(strata) == 1L) {
      if (!strata %in% names(data)) {
        stop("strata column '", strata, "' not found in data.", call. = FALSE)
      }
      data[[strata]]
    } else {
      if (length(strata) != nrow(data)) {
        stop("strata must be a column name or a vector of length nrow(data).",
             call. = FALSE)
      }
      strata
    }
    if (anyNA(strata_values)) stop("strata must not contain NA.", call. = FALSE)
    strata_chr <- as.character(strata_values)
    per_subject <- tapply(strata_chr, factor(subject_chr, levels = ids),
                          function(z) unique(z))
    if (any(lengths(per_subject) != 1L)) {
      stop("strata must be constant within subject; subject(s) ",
           paste(ids[lengths(per_subject) != 1L], collapse = ", "),
           " span multiple strata.", call. = FALSE)
    }
    strata_of_subject <- stats::setNames(
      vapply(per_subject, function(z) z[1], character(1)), ids)
    strata_sizes <- table(strata_of_subject)
    if (any(strata_sizes < 2L)) {
      stop("each stratum needs at least two subjects to resample; stratum ",
           paste(names(strata_sizes)[strata_sizes < 2L], collapse = ", "),
           " has fewer.", call. = FALSE)
    }
  }

  n_subjects <- length(ids)
  min_stratum <- if (is.null(strata_sizes)) n_subjects else min(strata_sizes)
  if (n_subjects < 20L || min_stratum < 10L) {
    warning("only ", n_subjects, " subject(s)",
            if (!is.null(strata_sizes)) {
              paste0(" (smallest stratum: ", min_stratum, ")")
            },
            ": cluster-bootstrap ", method, " intervals at level ",
            format(level), " can undercover with so few subjects; ",
            "read the interval as approximate and prefer more subjects ",
            "over more replicates.", call. = FALSE)
  }

  # Preserve the caller's RNG state exactly, including its absence.
  if (!is.null(seed)) {
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    old_seed <- if (had_seed) get(".Random.seed", envir = .GlobalEnv,
                                  inherits = FALSE)
    on.exit({
      if (had_seed) {
        assign(".Random.seed", old_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    set.seed(seed)
  }

  check_statistic <- function(value, where) {
    if (!is.numeric(value) || !length(value)) {
      stop("statistic must return a non-empty numeric vector (", where, ").",
           call. = FALSE)
    }
    value
  }
  orig <- check_statistic(statistic(data), "original data")
  if (any(!is.finite(orig))) {
    stop("statistic on the original data must be finite; got ",
         paste(format(orig), collapse = ", "), ".", call. = FALSE)
  }
  orig_named <- !is.null(names(orig))
  stat_names <- names(orig) %||% paste0("V", seq_along(orig))
  if (any(!nzchar(stat_names))) stat_names[!nzchar(stat_names)] <-
    paste0("V", which(!nzchar(stat_names)))
  if (anyDuplicated(stat_names)) {
    stop("statistic names must be unique.", call. = FALSE)
  }
  names(orig) <- stat_names
  p <- length(orig)

  draw_subjects <- function() {
    if (is.null(strata_of_subject)) {
      sample(ids, length(ids), replace = TRUE)
    } else {
      unlist(lapply(split(ids, strata_of_subject), function(pool) {
        sample(pool, length(pool), replace = TRUE)
      }), use.names = FALSE)
    }
  }
  build_data <- function(take) {
    idx <- unlist(rows_by_subject[take], use.names = FALSE)
    z <- data[idx, , drop = FALSE]
    z[[subject]] <- rep(paste0(take, "_boot", seq_along(take)),
                        times = lengths(rows_by_subject[take]))
    rownames(z) <- NULL
    z
  }

  reps <- matrix(NA_real_, R, p, dimnames = list(NULL, stat_names))
  first_error <- NULL
  for (b in seq_len(R)) {
    value <- tryCatch(statistic(build_data(draw_subjects())),
                      error = function(e) e)
    if (inherits(value, "error")) {
      if (is.null(first_error)) first_error <- conditionMessage(value)
      next
    }
    if (!is.numeric(value) || length(value) != p) {
      stop("statistic must return a numeric vector of length ", p,
           " in every replicate; replicate ", b, " returned ",
           if (is.numeric(value)) paste0("length ", length(value))
           else class(value)[1], ".", call. = FALSE)
    }
    if (orig_named && !is.null(names(value)) &&
        !identical(names(value), stat_names)) {
      stop("statistic names changed in replicate ", b, " (",
           paste(names(value), collapse = ", "), " vs ",
           paste(stat_names, collapse = ", "), ").", call. = FALSE)
    }
    reps[b, ] <- as.numeric(value)
  }
  reps[!is.finite(reps)] <- NA_real_
  r_effective <- colSums(!is.na(reps))
  r_failed <- R - r_effective
  if (any(r_failed > 0L)) {
    warning("statistic failed or returned NA/non-finite in ",
            paste0(stat_names[r_failed > 0L], ": ",
                   r_failed[r_failed > 0L], "/", R, collapse = "; "),
            " replicate(s)",
            if (!is.null(first_error)) {
              paste0(" (first error: ", first_error, ")")
            },
            "; intervals use the effective replicates only",
            if (is.null(strata)) {
              ". If a group can vanish under resampling, use strata = to resample within groups"
            },
            ".", call. = FALSE)
  }

  # Leave-one-subject-out jackknife, only needed for BCa acceleration.
  jack <- NULL
  if (method == "bca") {
    jack <- matrix(NA_real_, n_subjects, p, dimnames = list(ids, stat_names))
    for (i in seq_along(ids)) {
      keep <- ids[-i]
      idx <- unlist(rows_by_subject[keep], use.names = FALSE)
      value <- tryCatch(statistic(data[idx, , drop = FALSE]),
                        error = function(e) NULL)
      if (is.numeric(value) && length(value) == p) {
        jack[i, ] <- as.numeric(value)
      }
    }
    jack[!is.finite(jack)] <- NA_real_
  }

  alpha <- 1 - level
  probs <- c(alpha / 2, 1 - alpha / 2)
  interval_rows <- lapply(seq_len(p), function(j) {
    x <- reps[!is.na(reps[, j]), j]
    r_eff <- length(x)
    se <- if (r_eff >= 2L) stats::sd(x) else NA_real_
    lower <- upper <- NA_real_
    method_used <- method
    if (r_eff >= 2L) {
      q <- function(pr) as.numeric(stats::quantile(x, probs = pr,
                                                   names = FALSE))
      if (method == "percentile") {
        lower <- q(probs[1]); upper <- q(probs[2])
      } else if (method == "basic") {
        lower <- 2 * orig[j] - q(probs[2])
        upper <- 2 * orig[j] - q(probs[1])
      } else {  # bca
        prop_below <- (sum(x < orig[j]) + 0.5 * sum(x == orig[j])) / r_eff
        jack_j <- jack[, j]
        jack_j <- jack_j[!is.na(jack_j)]
        accel <- NA_real_
        if (length(jack_j) >= 3L) {
          d <- mean(jack_j) - jack_j
          denom <- 6 * (sum(d^2))^1.5
          if (is.finite(denom) && denom > 0) accel <- sum(d^3) / denom
        }
        adjusted <- NULL
        if (prop_below > 0 && prop_below < 1 && is.finite(accel)) {
          z0 <- stats::qnorm(prop_below)
          z <- stats::qnorm(probs)
          denom <- 1 - accel * (z0 + z)
          if (all(denom != 0)) {
            adjusted <- stats::pnorm(z0 + (z0 + z) / denom)
          }
          if (!is.null(adjusted) &&
              (any(!is.finite(adjusted)) || any(adjusted <= 0) ||
               any(adjusted >= 1) || adjusted[1] >= adjusted[2])) {
            adjusted <- NULL
          }
        }
        if (is.null(adjusted)) {
          method_used <- "percentile (BCa fallback)"
          warning("BCa interval not computable for statistic '",
                  stat_names[j], "' (replicates on one side of the ",
                  "estimate or degenerate jackknife); using the ",
                  "percentile interval for it.", call. = FALSE)
          lower <- q(probs[1]); upper <- q(probs[2])
        } else {
          lower <- q(adjusted[1]); upper <- q(adjusted[2])
        }
      }
    }
    data.frame(statistic = stat_names[j], lower = lower, upper = upper,
               level = level, method = method, method_used = method_used,
               estimate = unname(orig[j]), se = se,
               mcse = if (is.finite(se)) se / sqrt(r_eff) else NA_real_,
               R = R, R_effective = r_eff, R_failed = R - r_eff,
               stringsAsFactors = FALSE)
  })
  interval <- tibble::as_tibble(do.call(rbind, interval_rows))
  list(estimate = orig, replicates = reps, interval = interval,
       level = level, method = method, n_subjects = n_subjects,
       strata_sizes = if (is.null(strata_sizes)) NULL else
         stats::setNames(as.integer(strata_sizes), names(strata_sizes)),
       seed = seed)
}

#' Evaluate sensitivity to reduced acquisition frequency
#'
#' @param data Long-form data for one or more subject trajectories.
#' @param time Time column.
#' @param value Value column.
#' @param subject Optional subject identifier.
#' @param every Integer acquisition thinning factors.
#' @param metric `"auc"`, `"maximum"`, or `"max_slope"`.
#' @return A tibble comparing full and thinned estimates.
#' @export
#' @examples
#' d <- subset(pheno_data("growth_series"),trait=="leaf_area")
#' pheno_sampling_sensitivity(d,"day","value","plant_id",every=c(2,3),metric="auc")
#' pheno_sampling_sensitivity(d,"day","value","plant_id",every=2,metric="maximum")
#' pheno_sampling_sensitivity(subset(d,plant_id=="P01"),"day","value",
#'   every=c(2,4),metric="max_slope")
pheno_sampling_sensitivity <- function(data,time,value,subject=NULL,every=c(2L,3L,4L),metric=c("auc","maximum","max_slope")) {
  metric<-match.arg(metric);key<-if(is.null(subject))factor(rep("series",nrow(data))) else factor(data[[subject]]);calc<-function(z){t<-as.numeric(z[[time]]);y<-z[[value]];o<-order(t);t<-t[o];y<-y[o];switch(metric,auc=.pheno_auc_numeric(t,y),maximum=max(y,na.rm=TRUE),max_slope=if(length(t)>1)max(diff(y)/diff(t),na.rm=TRUE)else NA_real_)};rows<-list();for(nm in levels(key)){z<-data[key==nm,,drop=FALSE];full<-calc(z);for(k in every){o<-order(z[[time]]);zz<-z[o,,drop=FALSE];zz<-zz[seq(1,nrow(zz),by=as.integer(k)),,drop=FALSE];est<-calc(zz);rows[[length(rows)+1L]]<-data.frame(series=nm,every=k,metric=metric,full=full,thinned=est,relative_error=if(abs(full)<.pheno_eps)NA_real_ else (est-full)/abs(full))}};tibble::as_tibble(do.call(rbind,rows))
}

#' Convert dynamic analyses to one-row-per-subject trait tables
#'
#' Summaries are consistent with and without `trait`: `minimum` is always
#' present, and every subject (or subject-trait) row declares `n`, `n_na`
#' and the observed time span. Missing values are never silent: their count
#' is in the table and a warning is issued; AUC bridges gaps linearly
#' between neighbouring finite observations (declared in the warning).
#'
#' @param data Long-form data frame.
#' @param subject Subject identifier column.
#' @param time Time column.
#' @param value Value column.
#' @param trait Optional trait column. If supplied, summaries are generated
#'   for each subject-trait combination and widened into prefixed columns
#'   (including `<trait>_minimum`, `<trait>_n`, `<trait>_n_na`,
#'   `<trait>_time_min`, `<trait>_time_max`).
#' @return A tidy subject-level phenotype table (tibble).
#' @export
#' @examples
#' d <- pheno_data("growth_series")
#' pheno_tidy(d, "plant_id", "day", "value", "trait")
#' pheno_tidy(subset(d, trait == "leaf_area"), "plant_id", "day", "value")
#' head(pheno_tidy(d, "plant_id", "day", "value", "trait"), 3)
pheno_tidy <- function(data, subject, time, value, trait = NULL) {
  if (!is.data.frame(data))
    stop("OmniPhenoR: `data` must be a data frame.", call. = FALSE)
  need <- c(subject, time, value, trait)
  missing_cols <- setdiff(need, names(data))
  if (length(missing_cols))
    stop(sprintf("OmniPhenoR: column(s) not found in `data`: %s. Available: %s.",
                 paste(missing_cols, collapse = ", "),
                 paste(names(data), collapse = ", ")), call. = FALSE)
  summarise_rows <- function(ii) {
    t <- as.numeric(data[[time]][ii]); y <- as.numeric(data[[value]][ii])
    o <- order(t); t <- t[o]; y <- y[o]
    n_na <- sum(!is.finite(y) | !is.finite(t))
    ok <- is.finite(t) & is.finite(y)
    slopes <- if (sum(ok) > 1L) diff(y[ok]) / diff(t[ok]) else numeric()
    slopes <- slopes[is.finite(slopes)]
    data.frame(
      auc = .pheno_auc_numeric(t, y, na_action = "omit"),
      minimum = if (any(ok)) min(y[ok]) else NA_real_,
      maximum = if (any(ok)) max(y[ok]) else NA_real_,
      max_slope = if (length(slopes)) max(slopes) else NA_real_,
      n = length(ii), n_na = n_na,
      time_min = if (any(is.finite(t))) min(t[is.finite(t)]) else NA_real_,
      time_max = if (any(is.finite(t))) max(t[is.finite(t)]) else NA_real_,
      stringsAsFactors = FALSE)
  }
  total_na <- sum(!is.finite(as.numeric(data[[value]])) |
                  !is.finite(as.numeric(data[[time]])))
  if (total_na > 0L)
    warning(sprintf(paste0("OmniPhenoR: %d non-finite time/value observation(s); ",
                           "counts are in `n_na`, AUC bridges gaps linearly, ",
                           "and extrema/slopes use finite observations only."),
                    total_na), call. = FALSE)
  if (is.null(trait)) {
    key <- factor(data[[subject]])
    rows <- lapply(split(seq_len(nrow(data)), key), function(ii)
      cbind(subject = as.character(data[[subject]][ii[1]]),
            summarise_rows(ii), stringsAsFactors = FALSE))
    return(tibble::as_tibble(do.call(rbind, rows)))
  }
  key <- interaction(data[[subject]], data[[trait]], drop = TRUE,
                     lex.order = TRUE)
  long <- do.call(rbind, lapply(split(seq_len(nrow(data)), key), function(ii)
    cbind(subject = as.character(data[[subject]][ii[1]]),
          trait = as.character(data[[trait]][ii[1]]),
          summarise_rows(ii), stringsAsFactors = FALSE)))
  ids <- unique(long$subject)
  out <- data.frame(subject = ids, stringsAsFactors = FALSE)
  metrics <- c("auc", "minimum", "maximum", "max_slope", "n", "n_na",
               "time_min", "time_max")
  for (tr in unique(long$trait)) {
    zz <- long[long$trait == tr, ]
    for (m in metrics) {
      map <- stats::setNames(zz[[m]], zz$subject)
      out[[paste(tr, m, sep = "_")]] <- unname(map[ids])
    }
  }
  tibble::as_tibble(out)
}

#' Plot individual and group longitudinal trajectories
#'
#' Columns are validated at call time. Individual trajectories show points
#' and lines; the group summary is the mean with a labelled 95% t-interval
#' band (mean +/- t SE, with the per-point `n` range in the caption).
#' Groups differ by colour and linetype (colourblind-safe palette), and
#' missing values are counted in the caption.
#'
#' @param data Long-form data frame.
#' @param time Time column.
#' @param value Value column.
#' @param subject Optional subject identifier column.
#' @param group Optional treatment/genotype group column.
#' @param show_individual Show subject trajectories (points + lines).
#' @param summary Add group mean trajectories with a 95% interval band.
#' @return A ggplot object.
#' @export
#' @examples
#' d <- subset(pheno_data("growth_series"), trait == "leaf_area")
#' pheno_plot_series(d, "day", "value", "plant_id", "treatment")
#' pheno_plot_series(d, "day", "value", "plant_id", "treatment",
#'                   show_individual = FALSE)
#' pheno_plot_series(subset(d, treatment == "control"), "day", "value",
#'                   "plant_id", summary = TRUE)
pheno_plot_series <- function(data, time, value, subject = NULL, group = NULL,
                              show_individual = TRUE, summary = TRUE) {
  if (!is.data.frame(data))
    stop("OmniPhenoR: `data` must be a data frame.", call. = FALSE)
  need <- c(time, value, subject, group)
  missing_cols <- setdiff(need, names(data))
  if (length(missing_cols))
    stop(sprintf("OmniPhenoR: column(s) not found in `data`: %s. Available: %s.",
                 paste(missing_cols, collapse = ", "),
                 paste(names(data), collapse = ", ")), call. = FALSE)
  d <- data.frame(
    time = as.numeric(data[[time]]), value = as.numeric(data[[value]]),
    subject = if (!is.null(subject)) as.character(data[[subject]]) else "series",
    group = if (!is.null(group)) as.character(data[[group]]) else "all",
    stringsAsFactors = FALSE)
  n_na <- sum(!is.finite(d$value) | !is.finite(d$time))
  ng <- length(unique(d$group))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$time, y = .data$value))
  if (isTRUE(show_individual)) {
    p <- p + ggplot2::geom_line(
           ggplot2::aes(group = .data$subject, colour = .data$group,
                        linetype = .data$group), alpha = 0.45) +
      ggplot2::geom_point(ggplot2::aes(colour = .data$group,
                                       shape = .data$group),
                          size = 1.4, alpha = 0.7)
  }
  band_note <- "No summary band requested."
  if (isTRUE(summary)) {
    key <- interaction(d$group, d$time, drop = TRUE)
    agg <- do.call(rbind, lapply(split(seq_len(nrow(d)), key), function(ii) {
      y <- d$value[ii]; y <- y[is.finite(y)]
      n <- length(y); m <- if (n) mean(y) else NA_real_
      se <- if (n > 1) stats::sd(y) / sqrt(n) else NA_real_
      crit <- if (n > 1) stats::qt(0.975, n - 1) else NA_real_
      data.frame(group = d$group[ii[1]], time = d$time[ii[1]], mean = m,
                 ymin = m - crit * se, ymax = m + crit * se, n = n,
                 stringsAsFactors = FALSE)
    }))
    p <- p + ggplot2::geom_ribbon(
           data = agg,
           ggplot2::aes(x = .data$time, ymin = .data$ymin, ymax = .data$ymax,
                        fill = .data$group, group = .data$group),
           alpha = 0.18, colour = NA, inherit.aes = FALSE) +
      ggplot2::geom_line(
        data = agg,
        ggplot2::aes(x = .data$time, y = .data$mean, colour = .data$group,
                     linetype = .data$group, group = .data$group),
        linewidth = 1, inherit.aes = FALSE) +
      ggplot2::geom_point(
        data = agg,
        ggplot2::aes(x = .data$time, y = .data$mean, colour = .data$group,
                     shape = .data$group),
        size = 2, inherit.aes = FALSE) +
      ggplot2::scale_fill_manual(values = .pres_palette(max(1L, ng)))
    band_note <- sprintf(paste0("Thick line is the group mean; band is mean ",
                                "+/- 95%% t interval (t x SE), n per point %d-%d."),
                         min(agg$n), max(agg$n))
  }
  p + ggplot2::scale_colour_manual(values = .pres_palette(max(1L, ng))) +
    ggplot2::scale_shape_manual(values = .pres_shapes(ng)) +
    theme_pheno() +
    ggplot2::labs(
      title = "Longitudinal trajectories",
      subtitle = sprintf("%d subject(s), %d group(s)",
                         length(unique(d$subject)), ng),
      caption = .pres_caption(band_note, n_na = n_na),
      x = time, y = value, colour = group %||% "group",
      linetype = group %||% "group", shape = group %||% "group",
      fill = group %||% "group",
      alt = "Individual longitudinal trajectories with group means and interval band.")
}
