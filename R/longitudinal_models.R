# Repeated measures and temporal inference --------------------------------

#' Flag longitudinal outliers without deleting them
#'
#' @param x Numeric response, data frame, or `pheno_series`.
#' @param time Time vector or column name.
#' @param value Value-column name when needed.
#' @param method `"local_mad"` or `"loess_residual"`.
#' @param threshold Standardized threshold.
#' @param window Local window radius for the MAD method.
#' @return A tibble with score and logical outlier flag.
#' @export
#' @examples
#' d <- subset(pheno_data("growth_series"), plant_id == "P01" & trait == "leaf_area")
#' pheno_time_outliers(d, "day", "value")
#' pheno_time_outliers(d, "day", "value", method = "loess_residual")
#' pheno_time_outliers(data.frame(day=1:7,value=c(1,2,3,20,5,6,7)), "day", "value", threshold = 2)
pheno_time_outliers <- function(x, time = NULL, value = NULL,
                                method = c("local_mad", "loess_residual"), threshold = 3.5, window = 2L) {
  method <- match.arg(method); z <- .pheno_xy(x, time, value); o <- order(z$time); t <- z$time[o]; y <- z$value[o]
  if (method == "loess_residual") {
    fit <- stats::loess(y ~ t, span = 0.6, control = stats::loess.control(surface = "direct")); pred <- stats::predict(fit)
    r <- y - pred; med <- stats::median(r, na.rm = TRUE); madv <- stats::mad(r, center = med, constant = 1, na.rm = TRUE)
    score <- abs(r - med) / max(madv, .pheno_eps)
  } else {
    score <- numeric(length(y)); w <- as.integer(window)
    for (i in seq_along(y)) {
      ii <- max(1, i-w):min(length(y), i+w); med <- stats::median(y[ii], na.rm = TRUE); madv <- stats::mad(y[ii], center = med, constant = 1, na.rm = TRUE)
      score[i] <- abs(y[i] - med) / max(madv, .pheno_eps)
    }
  }
  tibble::tibble(time = t, value = y, score = score, outlier = score > threshold, method = method)
}

#' List supported repeated-measures correlation structures
#'
#' @return A tibble describing native names and `nlme` equivalents.
#' @export
#' @examples
#' pheno_correlation_structures()
#' subset(pheno_correlation_structures(), engine == "nlme")
#' pheno_correlation_structures()[, c("name","description")]
pheno_correlation_structures <- function() {
  tibble::tibble(name = c("independence","compound_symmetry","ar1","car1","gaussian","exponential"),
                 engine = c("lm/nlme","nlme","nlme","nlme","nlme","nlme"),
                 nlme_class = c(NA,"corCompSymm","corAR1","corCAR1","corGaus","corExp"),
                 description = c("no residual correlation","constant within-subject correlation","discrete AR(1)",
                                 "continuous AR(1)","Gaussian spatial/temporal correlation","exponential correlation"))
}

.pheno_nlme_cor <- function(name, time, subject) {
  form <- stats::as.formula(paste0("~", time, "|", subject))
  switch(name,
         independence = NULL,
         compound_symmetry = nlme::corCompSymm(form = form),
         ar1 = nlme::corAR1(form = form),
         car1 = nlme::corCAR1(form = form),
         gaussian = nlme::corGaus(form = form),
         exponential = nlme::corExp(form = form))
}

.pheno_constant_within <- function(data, col, subject) {
  v <- data[[col]]; s <- data[[subject]]
  ok <- !is.na(v) & !is.na(s)
  if (!any(ok)) return(FALSE)
  all(vapply(split(v[ok], s[ok]), function(z) length(unique(z)) <= 1L, logical(1)))
}

#' Fit a repeated-measures phenotype model
#'
#' The function preserves subject identity and exposes the residual correlation
#' assumption. `nlme` is preferred when correlation structures are required;
#' `lme4` and an explicit fixed-subject `lm` fallback are also available.
#'
#' @param data Data frame or `pheno_series`.
#' @param response Response column.
#' @param time Time column.
#' @param treatment Optional treatment/group column.
#' @param subject Subject identifier.
#' @param block Optional block column.
#' @param engine `"nlme"`, `"lme4"`, or `"lm"`.
#' @param correlation Residual correlation structure.
#' @param random_slope Include a random time slope when supported.
#' @param method `"REML"` or `"ML"` for mixed models. The `lm` fallback is
#'   an ordinary-least-squares (ML) fit regardless of `method`, and the
#'   returned object records that effective method.
#' @return A `pheno_repeated_fit` object.
#' @details
#' `treatment`, `block`, and `subject` are always coerced to factors, so
#' numeric treatment/block codes are modelled as categorical levels, not as
#' continuous covariates. With `engine = "lm"`, subject enters as a fixed
#' effect; a treatment (or block) that is constant within subject is then
#' aliased with the subject effects and its main effect is not separately
#' estimable (the `time:treatment` interaction remains estimable). That
#' aliasing is reported with a warning naming the aliased coefficients
#' instead of being left as silent `NA` coefficients.
#' @export
#' @references
#' Pinheiro JC, Bates DM (2000). *Mixed-Effects Models in S and S-PLUS*.
#' \doi{10.1007/b98882}.
#' @examples
#' d <- subset(pheno_data("growth_series"), trait == "leaf_area")
#' m1 <- pheno_repeated(d, "value", "day", "treatment", "plant_id", engine = "lm")
#' m2 <- pheno_repeated(d, "value", "day", subject = "plant_id", engine = "lm")
#' if (requireNamespace("nlme", quietly = TRUE)) {
#'   m3 <- pheno_repeated(
#'     d, "value", "day", "treatment", "plant_id",
#'     engine = "nlme", correlation = "ar1"
#'   )
#' }
pheno_repeated <- function(data, response, time, treatment = NULL, subject, block = NULL,
                           engine = c("nlme", "lme4", "lm"),
                           correlation = c("independence", "compound_symmetry", "ar1", "car1", "gaussian", "exponential"),
                           random_slope = TRUE, method = c("REML", "ML")) {
  engine <- match.arg(engine); correlation <- match.arg(correlation); method <- match.arg(method)
  if (!is.data.frame(data)) stop("data must be a data frame or pheno_series.", call. = FALSE)
  needed <- c(response,time,treatment,subject,block); needed <- needed[!is.null(needed)]
  if (length(setdiff(needed,names(data)))) stop("Model columns are missing.", call. = FALSE)
  # Treatment, block, and subject are categorical by design: coerce to factor
  # so numeric codes are not silently fitted as continuous covariates.
  data <- as.data.frame(data)
  for (col in c(treatment, block, subject)) data[[col]] <- factor(data[[col]])
  rhs <- time; if (!is.null(treatment)) rhs <- paste0(time, "*", treatment); if (!is.null(block)) rhs <- paste(rhs, block, sep = "+")
  fixed <- stats::as.formula(paste(response, "~", rhs))
  fit <- if (engine == "nlme") {
    if (!requireNamespace("nlme", quietly = TRUE)) stop("engine='nlme' requires optional package nlme.", call. = FALSE)
    random <- if (isTRUE(random_slope)) stats::as.formula(paste0("~", time, "|", subject)) else stats::as.formula(paste0("~1|", subject))
    corobj <- .pheno_nlme_cor(correlation, time, subject)
    nlme::lme(fixed = fixed, random = random, correlation = corobj, data = data, method = method, na.action = stats::na.exclude)
  } else if (engine == "lme4") {
    if (!requireNamespace("lme4", quietly = TRUE)) stop("engine='lme4' requires optional package lme4.", call. = FALSE)
    if (correlation != "independence") warning("lme4 engine does not model the requested residual correlation; using independence.", call. = FALSE)
    rr <- if (isTRUE(random_slope)) paste0("(1+",time,"|",subject,")") else paste0("(1|",subject,")")
    lme4::lmer(stats::as.formula(paste(response,"~",rhs,"+",rr)), data = data, REML = method == "REML")
  } else {
    if (correlation != "independence") warning("lm fallback does not model residual correlation; using independence.", call. = FALSE)
    fit <- stats::lm(stats::as.formula(paste(response,"~",rhs,"+factor(",subject,")")), data = data, na.action = stats::na.exclude)
    # Subject is a fixed effect here, so any between-subject term (treatment
    # or block constant within subject) is aliased with the subject effects.
    aliased_terms <- c(
      if (!is.null(treatment) && .pheno_constant_within(data, treatment, subject)) treatment,
      if (!is.null(block) && .pheno_constant_within(data, block, subject)) block
    )
    aliased_coef <- names(stats::coef(fit))[is.na(stats::coef(fit))]
    if (length(aliased_terms) || length(aliased_coef)) {
      warning(
        "lm fallback: ",
        if (length(aliased_terms))
          sprintf("%s is constant within subject and aliased with the fixed subject effects; its main effect is not separately estimable (the time interaction remains estimable). ",
                  paste(aliased_terms, collapse = " and ")),
        if (length(aliased_coef))
          sprintf("Aliased (NA) coefficient(s): %s. ", paste(aliased_coef, collapse = ", ")),
        "Use engine = \"nlme\" or \"lme4\" (random subject effects) to estimate between-subject main effects.",
        call. = FALSE)
    }
    fit
  }
  structure(list(fit=fit, engine=engine, correlation=correlation, response=response, time=time,
                 treatment=treatment, subject=subject, block=block, random_slope=random_slope,
                 method=if (engine == "lm") "ML" else method),
            class="pheno_repeated_fit")
}

#' @rdname pheno-print-core
#' @export
print.pheno_repeated_fit <- function(x, ...) {
  cat("<pheno_repeated_fit>", x$engine, "\n")
  cat("  correlation:", x$correlation, "\n")
  cat("  response:", x$response, " time:", x$time, " subject:", x$subject, "\n")
  invisible(x)
}

#' Compare repeated-measures model candidates
#' @param ... `pheno_repeated_fit` objects or underlying fitted model objects.
#' @return A tibble containing AIC, BIC, log-likelihood, estimation method,
#'   and fixed-effects formula where available.
#' @details
#' Information criteria are only comparable under a common likelihood, so
#' invalid comparisons are refused rather than tabulated: mixing ML and
#' REML fits is an error (the `lm` fallback counts as ML; an `mgcv::gam`
#' fitted with `method = "REML"`/`"P-REML"`/`"fREML"` counts as REML, not
#' ML, even though it inherits from `lm`, and a `gam` fitted by GCV is
#' reported as method-unknown with a warning), REML fits with different
#' fixed-effects structures are an error (refit with `method = "ML"` to
#' compare fixed effects; REML remains valid for comparing
#' random/correlation structures under identical fixed effects), and fits
#' with different responses or different numbers of observations are an
#' error. Fixed-effects structures are compared after canonicalisation --
#' interaction components are sorted (`day:trt` equals `trt:day`) and
#' `I()` wrappers are removed (`I(day)` equals `day`, `I(day^2)` equals
#' `day^2`) -- so merely respelling the same structure is not refused.
#'
#' Same response name and same `n` are not enough: the response **values**
#' actually fitted (taken from each fit's model frame, in fitted order)
#' must agree, and so must the prior weights. Two fits to different data
#' that happen to share a response name and sample size, or one weighted
#' and one unweighted fit, are therefore refused rather than tabulated.
#' If a fit's model frame cannot be recovered, a warning states that this
#' data/weights comparability was not verified for it.
#' @export
#' @examples
#' d <- subset(pheno_data("growth_series"), trait == "leaf_area")
#' a <- pheno_repeated(d,"value","day","treatment","plant_id",engine="lm")
#' b <- pheno_repeated(d,"value","day",subject="plant_id",engine="lm")
#' pheno_repeated_compare(a,b)
pheno_repeated_compare <- function(...) {
  xs <- list(...); if (!length(xs)) stop("Supply at least one fitted model.", call. = FALSE)
  info <- lapply(xs, .pheno_fit_info)
  if (length(xs) > 1L) {
    methods <- vapply(info, `[[`, character(1), "method")
    if (any(is.na(methods)))
      warning("Could not determine the estimation method (ML/REML) of model(s) ",
              paste(which(is.na(methods)), collapse = ", "),
              "; ML/REML comparability was not verified for them.", call. = FALSE)
    known <- unique(methods[!is.na(methods)])
    if (length(known) > 1L)
      stop("Cannot compare ML and REML fits by AIC/BIC/logLik: the likelihoods are not on a common scale. ",
           "Refit all candidates with the same method (ML to compare fixed effects, REML only under identical fixed effects).",
           call. = FALSE)
    fixed <- vapply(info, `[[`, character(1), "fixed")
    if (identical(known, "REML") && length(unique(fixed)) > 1L)
      stop("Cannot compare REML fits with different fixed-effects structures by AIC/BIC/logLik: ",
           paste(unique(fixed), collapse = " vs "), ". ",
           "Refit with method = \"ML\" to compare fixed effects; REML comparison is valid only for random/correlation structures under identical fixed effects.",
           call. = FALSE)
    responses <- vapply(info, `[[`, character(1), "response")
    if (length(unique(responses[!is.na(responses)])) > 1L)
      stop("Cannot compare fits with different responses: ",
           paste(unique(responses), collapse = ", "), ".", call. = FALSE)
    nobs <- vapply(info, `[[`, numeric(1), "nobs")
    if (length(unique(nobs[is.finite(nobs)])) > 1L)
      stop("Cannot compare fits fitted to different numbers of observations (",
           paste(nobs, collapse = ", "),
           "); refit all candidates on the same observations.", call. = FALSE)
    # Same response name and n do not imply same data: fingerprint the
    # response values actually fitted (model.frame, in fitted order) and
    # the prior weights, and refuse mismatches.
    unverified <- which(vapply(info, function(z) is.null(z$response_values),
                               logical(1)))
    if (length(unverified))
      warning("Could not recover the model frame of model(s) ",
              paste(unverified, collapse = ", "),
              "; response-value/weights comparability was not verified ",
              "for them.", call. = FALSE)
    verified <- setdiff(seq_along(info), unverified)
    if (length(verified) > 1L) {
      ref <- info[[verified[1L]]]
      for (i in verified[-1L]) {
        if (!.pheno_values_match(ref$response_values,
                                 info[[i]]$response_values))
          stop("Cannot compare fits fitted to different response values ",
               "(model-frame fingerprint of model ", i,
               " differs from model ", verified[1L],
               ", even though the response name/n may agree); ",
               "refit all candidates on the same observations/data.",
               call. = FALSE)
        if (!.pheno_values_match(ref$weights, info[[i]]$weights))
          stop("Cannot compare fits with different prior weights ",
               "(weights of model ", i, " differ from model ",
               verified[1L], "); the weighted likelihoods are not on a ",
               "common scale. Refit all candidates with the same weights.",
               call. = FALSE)
      }
    }
  }
  rows <- lapply(seq_along(xs), function(i) {
    f <- info[[i]]$fit
    data.frame(model=i, AIC=tryCatch(stats::AIC(f),error=function(e)NA_real_),
               BIC=tryCatch(stats::BIC(f),error=function(e)NA_real_),
               logLik=tryCatch(as.numeric(stats::logLik(f)),error=function(e)NA_real_),
               method=info[[i]]$method, fixed_formula=info[[i]]$fixed,
               stringsAsFactors=FALSE)
  })
  tibble::as_tibble(do.call(rbind,rows))
}

# Estimation method, fixed-effects structure, response, nobs, and the
# model-frame fingerprint (response values actually fitted, in fitted
# order, plus prior weights) of a pheno_repeated_fit or a raw fitted
# model (lm/glm, mgcv::gam, nlme::lme/gls, lme4).
.pheno_fit_info <- function(x) {
  if (inherits(x, "pheno_repeated_fit")) {
    rhs <- x$time
    if (!is.null(x$treatment)) rhs <- paste0(x$time, "*", x$treatment)
    if (!is.null(x$block)) rhs <- paste(rhs, x$block, sep = "+")
    info <- list(fit = x$fit, method = x$method,
                 fixed = .pheno_fixed_key(
                   stats::as.formula(paste(x$response, "~", rhs))),
                 response = .pheno_canon_expr(x$response),
                 nobs = tryCatch(as.numeric(stats::nobs(x$fit)),
                                 error = function(e) NA_real_))
  } else {
    f <- x
    method <- if (inherits(f, "gam")) {
      # mgcv::gam inherits from glm/lm, so it must be classified before
      # the lm branch: method = "REML"/"P-REML"/"fREML" is REML, "ML"/
      # "P-ML" is ML, and GCV-type smoothing selection is neither.
      m <- if (!is.null(f$method)) toupper(f$method) else NA_character_
      if (is.na(m)) NA_character_
      else if (grepl("REML", m, fixed = TRUE)) "REML"
      else if (m %in% c("ML", "P-ML")) "ML"
      else NA_character_
    } else if (inherits(f, c("lme", "gls"))) {
      if (!is.null(f$method)) toupper(f$method) else NA_character_
    } else if (inherits(f, "merMod")) {
      if (requireNamespace("lme4", quietly = TRUE)) {
        if (isTRUE(lme4::isREML(f))) "REML" else "ML"
      } else NA_character_
    } else if (inherits(f, c("lm", "glm"))) {
      "ML"
    } else NA_character_
    form <- tryCatch(stats::formula(f), error = function(e) NULL)
    info <- list(fit = f, method = method,
                 fixed = if (is.null(form)) NA_character_
                         else .pheno_fixed_key(form),
                 response = if (is.null(form) || length(form) < 3L) {
                   NA_character_
                 } else {
                   .pheno_canon_expr(paste(deparse(form[[2L]]),
                                           collapse = ""))
                 },
                 nobs = tryCatch(as.numeric(stats::nobs(f)),
                                 error = function(e) NA_real_))
  }
  fp <- .pheno_fit_fingerprint(info$fit)
  info$response_values <- fp$response_values
  info$weights <- fp$weights
  info
}

# Model frame of a fitted model, or NULL when it cannot be recovered.
# nlme::lme/gls have no usable model.frame method (it does not return the
# fitted data), so their frame is rebuilt from the fixed-effects formula
# and nlme::getData(), dropping incomplete rows exactly as fitting did.
.pheno_model_frame <- function(f) {
  mf <- if (inherits(f, c("lme", "gls"))) {
    tryCatch({
      # lme stores the fitted data; gls does not, and nlme::getData()
      # then re-evaluates the call's data in an environment that may no
      # longer hold it, so it is only a fallback here (the caller has a
      # fitted + residuals fingerprint for that case).
      dat <- if (!is.null(f$data)) f$data
             else if (requireNamespace("nlme", quietly = TRUE))
               nlme::getData(f)
             else NULL
      if (is.null(dat)) NULL
      else stats::model.frame(stats::formula(f), data = dat,
                              na.action = stats::na.omit)
    }, error = function(e) NULL)
  } else {
    tryCatch(stats::model.frame(f), error = function(e) NULL)
  }
  if (!is.data.frame(mf) || !nrow(mf)) return(NULL)
  if (is.null(tryCatch(stats::model.response(mf),
                       error = function(e) NULL))) return(NULL)
  mf
}

# Fingerprint of the data actually fitted: response values from the
# model frame (flattened column-wise for matrix responses such as
# cbind(success, failure); factor responses as their level codes) and
# prior weights (all ones when unweighted, so an explicit weights = 1
# matches an unweighted fit). Both are NULL when no model frame can be
# recovered, which the caller reports as unverified comparability.
.pheno_fit_fingerprint <- function(f) {
  mf <- .pheno_model_frame(f)
  if (is.null(mf) && inherits(f, c("lme", "gls"))) {
    # No recoverable model frame (gls stores no data): these are
    # Gaussian identity-link fits with no prior weights, so the response
    # values actually fitted are exactly fitted + residuals, in fitted
    # order (NA-padded rows from na.exclude drop out).
    resp <- tryCatch(as.numeric(stats::fitted(f)) +
                       as.numeric(stats::residuals(f)),
                     error = function(e) NULL)
    if (!is.null(resp) && length(resp)) {
      resp <- resp[!is.na(resp)]
      return(list(response_values = resp,
                  weights = rep(1, length(resp))))
    }
  }
  if (is.null(mf))
    return(list(response_values = NULL, weights = NULL))
  resp <- stats::model.response(mf)
  resp <- if (is.factor(resp)) as.integer(resp)
          else if (is.matrix(resp) || is.data.frame(resp))
            as.numeric(as.matrix(resp))
          else if (is.numeric(resp) || is.logical(resp)) as.numeric(resp)
          else as.character(resp)
  w <- tryCatch(stats::model.weights(mf), error = function(e) NULL)
  if (is.null(w)) w <- rep(1, nrow(mf))
  list(response_values = resp, weights = as.numeric(w))
}

# Do two fingerprint vectors agree? Same length, same NA pattern, and
# (for numeric values) agreement to a tight relative tolerance, so data
# refitted unchanged match exactly while genuinely different response
# values or weights do not.
.pheno_values_match <- function(a, b) {
  if (length(a) != length(b)) return(FALSE)
  if (!identical(is.na(a), is.na(b))) return(FALSE)
  keep <- !is.na(a)
  if (is.numeric(a) && is.numeric(b)) {
    if (!any(keep)) return(TRUE)
    scale <- max(1, max(abs(a[keep])), max(abs(b[keep])))
    max(abs(a[keep] - b[keep])) <= 1e-12 * scale
  } else {
    identical(as.character(a[keep]), as.character(b[keep]))
  }
}

# Canonicalise one formula expression (a term label or the response):
# whitespace is removed and I() wrappers are stripped wherever they
# appear, so I(day) == day and I(day^2) == day^2, including nested cases
# such as I(log(day)) == log(day). Other calls (s(), poly(), log(), ...)
# are preserved verbatim, so genuinely different bases stay different.
.pheno_canon_expr <- function(z) {
  z <- gsub("\\s+", "", z)
  repeat {
    chars <- strsplit(z, "", fixed = TRUE)[[1L]]
    n <- length(chars)
    hit <- NA_integer_
    if (n >= 3L) {
      for (i in seq_len(n - 2L)) {
        # "I(" starting a token: not preceded by a name character, so
        # e.g. a variable called xI is not mistaken for the wrapper.
        if (chars[i] == "I" && chars[i + 1L] == "(" &&
            (i == 1L || !grepl("[A-Za-z0-9._]", chars[i - 1L]))) {
          hit <- i
          break
        }
      }
    }
    if (is.na(hit)) break
    depth <- 0L
    close <- NA_integer_
    for (j in (hit + 1L):n) {
      if (chars[j] == "(") depth <- depth + 1L
      else if (chars[j] == ")") {
        depth <- depth - 1L
        if (depth == 0L) {
          close <- j
          break
        }
      }
    }
    if (is.na(close)) break
    inner <- if (close > hit + 2L)
      paste(chars[(hit + 2L):(close - 1L)], collapse = "") else ""
    before <- if (hit > 1L) paste(chars[seq_len(hit - 1L)], collapse = "")
              else ""
    after <- if (close < n) paste(chars[(close + 1L):n], collapse = "")
             else ""
    z <- paste0(before, inner, after)
  }
  z
}

# Canonicalise one term label: canonicalise the expression, then sort
# the components of an interaction (split on top-level ":" only, so
# colons inside calls are untouched), making day:trt == trt:day and
# I(day):trt == trt:day. Three-way and higher interactions sort likewise.
.pheno_canon_term <- function(lab) {
  lab <- .pheno_canon_expr(lab)
  chars <- strsplit(lab, "", fixed = TRUE)[[1L]]
  depth <- 0L
  cuts <- integer(0)
  for (i in seq_along(chars)) {
    if (chars[i] %in% c("(", "[")) depth <- depth + 1L
    else if (chars[i] %in% c(")", "]")) depth <- depth - 1L
    else if (chars[i] == ":" && depth == 0L) cuts <- c(cuts, i)
  }
  if (!length(cuts)) return(lab)
  bounds <- c(0L, cuts, length(chars) + 1L)
  parts <- vapply(seq_len(length(bounds) - 1L), function(k) {
    lo <- bounds[k] + 1L
    hi <- bounds[k + 1L] - 1L
    if (hi < lo) "" else paste(chars[lo:hi], collapse = "")
  }, character(1))
  paste(sort(parts), collapse = ":")
}

# Canonical key for a fixed-effects structure: canonicalised response
# plus sorted canonicalised term labels, dropping random-effect terms
# (those containing "|") so lme4 formulas reduce to their fixed part.
.pheno_fixed_key <- function(form) {
  tt <- stats::terms(form)
  labs <- attr(tt, "term.labels")
  labs <- labs[!grepl("|", labs, fixed = TRUE)]
  labs <- vapply(labs, .pheno_canon_term, character(1), USE.NAMES = FALSE)
  response <- if (length(form) >= 3L)
    .pheno_canon_expr(paste(deparse(form[[2L]]), collapse = "")) else ""
  offsets <- attr(tt, "offset")
  offset_key <- if (length(offsets)) {
    vars <- attr(tt, "variables")
    paste0(" + ", paste(vapply(offsets, function(k)
      .pheno_canon_expr(paste(deparse(vars[[k + 1L]]), collapse = "")),
      character(1)), collapse = " + "))
  } else ""
  paste0(response, " ~ ", paste(sort(labs), collapse = " + "), offset_key,
         if (attr(tt, "intercept") == 0L) " - 1" else "")
}

#' Treatment contrasts at selected times
#'
#' Native contrasts use observed/aligned data and return group means and pairwise
#' differences. If a `pheno_repeated_fit` is supplied and `emmeans` is installed,
#' model-based estimated marginal means can be requested.
#'
#' @param data Data frame, `pheno_series`, or `pheno_repeated_fit`.
#' @param response Response column for raw-data contrasts.
#' @param time Time column.
#' @param treatment Treatment column.
#' @param at Numeric times of interest.
#' @param method `"observed"` or `"emmeans"`.
#' @param adjust Multiplicity adjustment passed to `emmeans` when used.
#' @return A list of means and contrasts, or an `emmeans` contrast object.
#' @export
#' @examples
#' d <- subset(pheno_data("growth_series"), trait == "leaf_area")
#' pheno_time_contrasts(d,"value","day","treatment",at=c(14,28))
#' pheno_time_contrasts(d,"value","day","treatment",at=21)
#' fit <- pheno_repeated(d, "value", "day", "treatment", "plant_id", engine = "lm")
#' pheno_time_contrasts(d, "value", "day", "treatment", at = 14)
pheno_time_contrasts <- function(data, response = NULL, time = NULL, treatment = NULL, at,
                                 method = c("observed","emmeans"), adjust = "tukey") {
  method <- match.arg(method)
  if (inherits(data,"pheno_repeated_fit") && method == "emmeans") {
    if (!requireNamespace("emmeans",quietly=TRUE)) stop("method='emmeans' requires optional package emmeans.",call.=FALSE)
    specs <- data$treatment; if (is.null(specs)) stop("The fitted model has no treatment term.",call.=FALSE)
    em <- emmeans::emmeans(data$fit, specs = specs, at = stats::setNames(list(at), data$time)); return(emmeans::contrast(em,"pairwise",adjust=adjust))
  }
  if (!is.data.frame(data)) stop("Raw-data contrasts require a data frame.",call.=FALSE)
  needed <- c(response,time,treatment); if (any(!needed %in% names(data))) stop("response, time, and treatment columns are required.",call.=FALSE)
  rows <- lapply(at,function(tt){z<-data[data[[time]]==tt,,drop=FALSE];m<-stats::aggregate(z[[response]],list(treatment=z[[treatment]]),mean,na.rm=TRUE);names(m)[2]<-"mean";m$time<-tt;m})
  means<-do.call(rbind,rows); cons<-list(); for(tt in unique(means$time)){z<-means[means$time==tt,];if(nrow(z)>1){cmb<-utils::combn(seq_len(nrow(z)),2);cons[[as.character(tt)]]<-data.frame(time=tt,contrast=paste(z$treatment[cmb[1,]],z$treatment[cmb[2,]],sep=" - "),difference=z$mean[cmb[1,]]-z$mean[cmb[2,]])}}
  list(means=tibble::as_tibble(means),contrasts=tibble::as_tibble(if(length(cons))do.call(rbind,cons) else data.frame()))
}

#' Compare whole treatment trajectories using dynamic summaries
#'
#' @param data Long-form data frame.
#' @param response Response column.
#' @param time Time column.
#' @param treatment Treatment column.
#' @param subject Optional subject column; if supplied, summaries are first
#'   computed per subject.
#' @return A tibble with AUC, peak, time-to-peak and maximum observed slope.
#' @export
#' @examples
#' d <- subset(pheno_data("growth_series"), trait == "leaf_area")
#' pheno_curve_compare(d,"value","day","treatment")
#' pheno_curve_compare(d,"value","day","treatment",subject="plant_id")
#' pheno_curve_compare(subset(d,treatment=="control"),"value","day","treatment")
pheno_curve_compare <- function(data,response,time,treatment,subject=NULL) {
  by <- if(is.null(subject)) treatment else c(treatment,subject); key<-.pheno_interaction(data, by)
  rows<-lapply(split(seq_len(nrow(data)),key),function(ii){t<-as.numeric(data[[time]][ii]);y<-data[[response]][ii];o<-order(t);t<-t[o];y<-y[o];s<-if(length(t)>1)diff(y)/diff(t) else NA_real_;data.frame(auc=.pheno_auc_numeric(t,y),peak=max(y,na.rm=TRUE),time_peak=t[which.max(y)],max_slope=if(all(!is.finite(s)))NA_real_ else max(s,na.rm=TRUE))})
  out<-do.call(rbind,rows);out$series<-rownames(out);rownames(out)<-NULL;tibble::as_tibble(out[c("series",setdiff(names(out),"series"))])
}

#' Diagnose a fitted temporal model
#' @param model `pheno_repeated_fit`, `pheno_growth`, or standard fitted model.
#' @return A list of residual diagnostics or growth-fit status.
#' @export
#' @examples
#' d <- subset(pheno_data("growth_series"), trait == "leaf_area")
#' m <- pheno_repeated(d,"value","day","treatment","plant_id",engine="lm")
#' pheno_model_diagnostics(m)
#' pheno_model_diagnostics(pheno_growth(subset(d,plant_id=="P01"),"day","value","linear"))
pheno_model_diagnostics <- function(model) {
  if(inherits(model,"pheno_growth")) return(tibble::tibble(series=names(model$fits),ok=!vapply(model$fits,inherits,logical(1),what="pheno_growth_failure")))
  f<-if(inherits(model,"pheno_repeated_fit"))model$fit else model
  r<-tryCatch(stats::residuals(f),error=function(e)NULL);fv<-tryCatch(stats::fitted(f),error=function(e)NULL)
  if(is.null(r))stop("Residuals are unavailable for this model.",call.=FALSE)
  list(summary=tibble::tibble(n=length(r),mean_residual=mean(r,na.rm=TRUE),sd_residual=stats::sd(r,na.rm=TRUE),cor_fitted_residual=if(!is.null(fv))stats::cor(fv,r,use="complete.obs")else NA_real_),residuals=tibble::tibble(fitted=fv,residual=r))
}
