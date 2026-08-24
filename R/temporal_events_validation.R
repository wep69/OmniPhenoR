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
#' @param data Long-form data frame.
#' @param subject Subject/plot identifier to resample as whole clusters.
#' @param statistic Function receiving a bootstrapped data frame and returning
#'   a numeric vector.
#' @param R Number of bootstrap replicates.
#' @param seed Random seed.
#' @return A list containing original estimate, bootstrap replicates and percentile intervals.
#' @export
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
pheno_time_bootstrap <- function(data,subject,statistic,R=200L,seed=123) {
  ids<-unique(as.character(data[[subject]]));if(length(ids)<2L)stop("At least two subjects are required.",call.=FALSE);set.seed(seed);orig<-statistic(data);reps<-matrix(NA_real_,as.integer(R),length(orig),dimnames=list(NULL,names(orig)%||%paste0("V",seq_along(orig))))
  for(b in seq_len(R)){take<-sample(ids,length(ids),replace=TRUE);pieces<-lapply(seq_along(take),function(i){z<-data[as.character(data[[subject]])==take[i],,drop=FALSE];z[[subject]]<-paste0(take[i],"_boot",i);z});reps[b,]<-statistic(do.call(rbind,pieces))}
  ci<-t(apply(reps,2,stats::quantile,probs=c(.025,.975),na.rm=TRUE));list(estimate=orig,replicates=reps,interval=tibble::as_tibble(data.frame(statistic=rownames(ci),lower=ci[,1],upper=ci[,2])))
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
#' @param data Long-form data frame.
#' @param subject Subject identifier.
#' @param time Time column.
#' @param value Value column.
#' @param trait Optional trait column. If supplied, summaries are generated for
#'   each subject-trait combination and widened into prefixed columns.
#' @return A tidy subject-level phenotype table.
#' @export
#' @examples
#' d <- pheno_data("growth_series")
#' pheno_tidy(d,"plant_id","day","value","trait")
#' pheno_tidy(subset(d,trait=="leaf_area"),"plant_id","day","value")
#' head(pheno_tidy(d,"plant_id","day","value","trait"),3)
pheno_tidy <- function(data,subject,time,value,trait=NULL) {
  if(is.null(trait)){key<-factor(data[[subject]]);rows<-lapply(split(seq_len(nrow(data)),key),function(ii){t<-as.numeric(data[[time]][ii]);y<-data[[value]][ii];o<-order(t);t<-t[o];y<-y[o];s<-if(length(t)>1)diff(y)/diff(t)else NA_real_;data.frame(subject=as.character(data[[subject]][ii[1]]),auc=.pheno_auc_numeric(t,y),minimum=min(y,na.rm=TRUE),maximum=max(y,na.rm=TRUE),max_slope=if(all(!is.finite(s)))NA_real_ else max(s,na.rm=TRUE))});return(tibble::as_tibble(do.call(rbind,rows)))}
  key<-interaction(data[[subject]],data[[trait]],drop=TRUE,lex.order=TRUE);long<-lapply(split(seq_len(nrow(data)),key),function(ii){t<-as.numeric(data[[time]][ii]);y<-data[[value]][ii];s<-if(length(t)>1)diff(y[order(t)])/diff(t[order(t)])else NA_real_;data.frame(subject=as.character(data[[subject]][ii[1]]),trait=as.character(data[[trait]][ii[1]]),auc=.pheno_auc_numeric(t,y),maximum=max(y,na.rm=TRUE),max_slope=if(all(!is.finite(s)))NA_real_ else max(s,na.rm=TRUE))});z<-do.call(rbind,long);ids<-unique(z$subject);out<-data.frame(subject=ids,stringsAsFactors=FALSE);for(tr in unique(z$trait)){zz<-z[z$trait==tr,];for(m in c("auc","maximum","max_slope")){map<-stats::setNames(zz[[m]],zz$subject);out[[paste(tr,m,sep="_")]]<-unname(map[ids])}};tibble::as_tibble(out)
}

#' Plot individual and group longitudinal trajectories
#'
#' @param data Long-form data frame.
#' @param time Time column.
#' @param value Value column.
#' @param subject Optional subject identifier.
#' @param group Optional treatment/genotype group.
#' @param show_individual Show subject trajectories.
#' @param summary Add group mean trajectories.
#' @return A ggplot object.
#' @export
#' @examples
#' d <- subset(pheno_data("growth_series"),trait=="leaf_area")
#' pheno_plot_series(d,"day","value","plant_id","treatment")
#' pheno_plot_series(d,"day","value","plant_id","treatment",show_individual=FALSE)
#' pheno_plot_series(subset(d,treatment=="control"),"day","value","plant_id",summary=TRUE)
pheno_plot_series <- function(data, time, value, subject = NULL, group = NULL,
                              show_individual = TRUE, summary = TRUE) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required.", call. = FALSE)
  p <- ggplot2::ggplot(data, ggplot2::aes(x = .data[[time]], y = .data[[value]]))
  if (isTRUE(show_individual) && !is.null(subject)) {
    if (is.null(group)) {
      p <- p + ggplot2::geom_line(ggplot2::aes(group = .data[[subject]]), alpha = .35)
    } else {
      p <- p + ggplot2::geom_line(
        ggplot2::aes(group = .data[[subject]], linetype = .data[[group]]), alpha = .35
      )
    }
  }
  if (isTRUE(summary)) {
    if (is.null(group)) {
      p <- p + ggplot2::stat_summary(fun = mean, geom = "line", linewidth = 1)
    } else {
      p <- p + ggplot2::stat_summary(
        ggplot2::aes(group = .data[[group]], linetype = .data[[group]]),
        fun = mean, geom = "line", linewidth = 1
      )
    }
  }
  p + ggplot2::theme_minimal() + ggplot2::labs(x = time, y = value)
}
