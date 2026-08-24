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
#' @param method `"REML"` or `"ML"` for mixed models.
#' @return A `pheno_repeated_fit` object.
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
    stats::lm(stats::as.formula(paste(response,"~",rhs,"+factor(",subject,")")), data = data, na.action = stats::na.exclude)
  }
  structure(list(fit=fit, engine=engine, correlation=correlation, response=response, time=time,
                 treatment=treatment, subject=subject, block=block, random_slope=random_slope, method=method),
            class="pheno_repeated_fit")
}

#' @export
print.pheno_repeated_fit <- function(x, ...) {
  cat("<pheno_repeated_fit>", x$engine, "\n")
  cat("  correlation:", x$correlation, "\n")
  cat("  response:", x$response, " time:", x$time, " subject:", x$subject, "\n")
  invisible(x)
}

#' Compare repeated-measures model candidates
#' @param ... `pheno_repeated_fit` objects or underlying fitted model objects.
#' @return A tibble containing AIC, BIC and log-likelihood where available.
#' @export
#' @examples
#' d <- subset(pheno_data("growth_series"), trait == "leaf_area")
#' a <- pheno_repeated(d,"value","day","treatment","plant_id",engine="lm")
#' b <- pheno_repeated(d,"value","day",subject="plant_id",engine="lm")
#' pheno_repeated_compare(a,b)
pheno_repeated_compare <- function(...) {
  xs <- list(...); if (!length(xs)) stop("Supply at least one fitted model.", call. = FALSE)
  rows <- lapply(seq_along(xs), function(i) {
    f <- xs[[i]]; if (inherits(f,"pheno_repeated_fit")) f <- f$fit
    data.frame(model=i, AIC=tryCatch(stats::AIC(f),error=function(e)NA_real_),
               BIC=tryCatch(stats::BIC(f),error=function(e)NA_real_),
               logLik=tryCatch(as.numeric(stats::logLik(f)),error=function(e)NA_real_))
  })
  tibble::as_tibble(do.call(rbind,rows))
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
