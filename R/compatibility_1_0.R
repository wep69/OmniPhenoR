
# OmniPhenoR 1.0.0 compatibility layer ------------------------------------
# These entry points existed only in the 0.5.0 development line. The 1.0.0
# consolidation keeps the richer 0.4 longitudinal API for overlapping names
# and retains these non-conflicting 0.5 entry points.

#' Calculate growing degree-days
#'
#' @param tmin,tmax Daily minimum and maximum temperature.
#' @param base Base temperature.
#' @param upper Optional upper threshold.
#' @param method `mean_clip` or `individual_clip`.
#' @param cumulative Return accumulated values.
#' @return Numeric vector.
#' @export
#' @examples
#' pheno_gdd(c(8,9,12), c(20,22,25), base=10)
#' pheno_gdd(c(8,9,12), c(20,22,25), base=10, method="individual_clip")
#' pheno_gdd(c(8,9,12), c(20,35,25), base=10, upper=30, cumulative=FALSE)
pheno_gdd <- function(tmin,tmax,base=0,upper=NULL,
                      method=c("mean_clip","individual_clip"),cumulative=TRUE){
  method<-match.arg(method);tmin<-as.numeric(tmin);tmax<-as.numeric(tmax)
  if(length(tmin)!=length(tmax))stop("tmin and tmax must have equal length.",call.=FALSE)
  if(!is.null(upper)){tmin<-pmin(tmin,upper);tmax<-pmin(tmax,upper)}
  if(method=="individual_clip"){
    tmin<-pmax(tmin,base);tmax<-pmax(tmax,base);d<-(tmin+tmax)/2-base
  } else d<-pmax((tmin+tmax)/2-base,0)
  d[!is.finite(d)]<-NA_real_
  if(cumulative)cumsum(replace(d,is.na(d),0)) else d
}

#' Standalone temporal interpolation
#' @param time,value Observed time and values.
#' @param grid Target grid.
#' @param method `linear` or `constant`.
#' @param max_gap Maximum distance to the nearest observation.
#' @return Tibble.
#' @export
#' @examples
#' pheno_interpolate(c(0,2,5),c(1,3,7),0:5)
#' pheno_interpolate(c(0,2,5),c(1,3,7),0:5,"constant")
#' pheno_interpolate(c(0,5),c(1,7),0:5,max_gap=1)
pheno_interpolate <- function(time,value,grid,method=c("linear","constant"),max_gap=Inf){
  method<-match.arg(method);t<-as.numeric(time);g<-as.numeric(grid)
  p<-stats::approx(t,value,xout=g,method=method,rule=1,ties="ordered")$y
  d<-vapply(g,function(z)min(abs(t-z)),numeric(1));p[d>max_gap]<-NA_real_
  tibble::tibble(time=grid,value=p,distance_to_observation=d)
}

#' Fit a compact single-trajectory growth model
#' @param time,value Time and phenotype.
#' @param model `linear`, `quadratic`, `logistic`, `gompertz`, or `spline`.
#' @return `pheno_growth_fit`.
#' @export
#' @examples
#' t<-0:10;y<-100/(1+exp(-(t-5)))
#' pheno_growth_fit(t,y,"logistic")
#' pheno_growth_fit(t,y,"gompertz")
#' pheno_growth_fit(t,y,"spline")
pheno_growth_fit <- function(time,value,
                             model=c("logistic","gompertz","linear","quadratic","spline")){
  model<-match.arg(model);t<-as.numeric(time);y<-as.numeric(value)
  ok<-is.finite(t)&is.finite(y);t<-t[ok];y<-y[ok];o<-order(t);t<-t[o];y<-y[o]
  if(length(t)<3L)stop("At least three observations are required.",call.=FALSE)
  if(model=="linear")fit<-stats::lm(y~t)
  else if(model=="quadratic")fit<-stats::lm(y~t+I(t^2))
  else if(model=="spline")fit<-stats::smooth.spline(t,y)
  else {
    A0<-max(y);mid<-t[which.min(abs(y-A0/2))];k0<-1/max(diff(range(t)),.pheno_eps)
    if(model=="logistic")
      fit<-stats::nls(y~A/(1+exp(-k*(t-t50))),start=list(A=A0,k=k0,t50=mid),
                      control=stats::nls.control(warnOnly=TRUE))
    else
      fit<-stats::nls(y~A*exp(-exp(-k*(t-ti))),start=list(A=A0,k=k0,ti=mid),
                      control=stats::nls.control(warnOnly=TRUE))
  }
  structure(list(model=model,fit=fit,time=t,value=y),class="pheno_growth_fit")
}

#' @export
print.pheno_growth_fit <- function(x,...){
  cat("<pheno_growth_fit>",x$model,"\n  n:",length(x$time),"\n");invisible(x)
}

#' Predict a compact growth fit
#' @param object `pheno_growth_fit`.
#' @param new_time Prediction times.
#' @return Tibble.
#' @export
#' @examples
#' f<-pheno_growth_fit(0:10,100/(1+exp(-(0:10-5))),"logistic")
#' pheno_growth_predict(f,0:10)
#' pheno_growth_predict(f,seq(0,10,.25))
#' pheno_growth_predict(f,c(2,5,8))
pheno_growth_predict <- function(object,new_time){
  if(!inherits(object,"pheno_growth_fit"))stop("object must be pheno_growth_fit.",call.=FALSE)
  g<-as.numeric(new_time)
  p<-if(object$model=="spline")stats::predict(object$fit,g)$y
     else as.numeric(stats::predict(object$fit,newdata=data.frame(t=g)))
  tibble::tibble(time=new_time,fitted=p)
}

#' Area under the disease progress curve
#' @param time,severity Assessment time and severity.
#' @param relative Return relative AUDPC.
#' @param severity_max Maximum severity scale.
#' @return Numeric scalar.
#' @export
#' @examples
#' pheno_audpc(c(0,7,14),c(0,10,40))
#' pheno_audpc(c(0,7,14),c(0,.1,.4),relative=TRUE,severity_max=1)
#' pheno_audpc(c(0,5,12,20),c(1,8,22,45))
pheno_audpc <- function(time,severity,relative=FALSE,severity_max=NULL){
  a<-.pheno_auc_numeric(as.numeric(time),as.numeric(severity))
  if(!relative)return(a)
  span<-diff(range(as.numeric(time),na.rm=TRUE))
  mx<-severity_max %||% max(severity,na.rm=TRUE)
  a/(span*mx)
}

#' Create a row-oriented experimental event registry
#' @param data Event data frame.
#' @param id Identity columns.
#' @param time Event time column.
#' @param event Event-name column.
#' @return `pheno_events`.
#' @export
#' @examples
#' pheno_events(data.frame(plant=1:2,day=5,event="stress"),"plant","day")
#' pheno_events(data.frame(plot=c("A","B"),day=c(10,12),event="inoculation"),"plot","day")
#' pheno_events(data.frame(plant=1,day=c(5,8),event=c("stress","rewater")),"plant","day")
pheno_events <- function(data,id,time,event="event"){
  miss<-setdiff(c(id,time,event),names(data))
  if(length(miss))stop("Missing columns: ",paste(miss,collapse=", "),call.=FALSE)
  structure(as.data.frame(data),class=c("pheno_events","data.frame"),
            id=id,time=time,event=event)
}

#' Detect gaps in a canonical longitudinal series
#' @param x `pheno_series`.
#' @param expected Expected step; median positive step if omitted.
#' @param multiplier Gap threshold.
#' @return Tibble.
#' @export
#' @examples
#' s<-pheno_series(data.frame(plant=1,day=c(0,1,5),trait="a",value=1:3),
#'   "plant","day","trait","value")
#' pheno_time_gaps(s)
#' pheno_time_gaps(s,expected=1)
#' pheno_time_gaps(s,expected=2,multiplier=1.5)
pheno_time_gaps <- function(x,expected=NULL,multiplier=1.5){
  if(!inherits(x,"pheno_series"))stop("x must be a pheno_series.",call.=FALSE)
  sp<-attr(x,"pheno_series_columns");grp<-.pheno_interaction(x,c(sp$id,sp$trait));out<-list()
  for(g in levels(grp)){
    ii<-which(grp==g);tt<-as.numeric(x[[sp$time]][ii]);o<-order(tt);tt<-tt[o];ii<-ii[o]
    dd<-diff(tt);ex<-expected %||% stats::median(dd[dd>0],na.rm=TRUE)
    hit<-which(is.finite(dd)&is.finite(ex)&dd>ex*multiplier)
    if(length(hit))out[[length(out)+1L]]<-data.frame(group=g,row_before=ii[hit],
      row_after=ii[hit+1L],gap=dd[hit],expected=ex)
  }
  if(!length(out))return(tibble::tibble(group=character(),row_before=integer(),
    row_after=integer(),gap=numeric(),expected=numeric()))
  tibble::as_tibble(do.call(rbind,out))
}

#' Add time since a registered event
#' @param x `pheno_series`.
#' @param events `pheno_events`.
#' @param event_name Event name.
#' @param output New column.
#' @return `pheno_series`.
#' @export
#' @examples
#' s<-pheno_series(data.frame(plant=1,day=1:8,trait="a",value=1:8),"plant","day","trait","value")
#' e<-pheno_events(data.frame(plant=1,day=5,event="stress"),"plant","day")
#' pheno_time_since_event(s,e,"stress")
#' pheno_time_since_event(s,e,"stress","days_from_stress")
#' head(pheno_time_since_event(s,e,"stress"))
pheno_time_since_event <- function(x,events,event_name,output="time_since_event"){
  if(!inherits(x,"pheno_series")||!inherits(events,"pheno_events"))
    stop("x must be pheno_series and events must be pheno_events.",call.=FALSE)
  sp<-attr(x,"pheno_series_columns");ids<-sp$id
  eid<-attr(events,"id");etm<-attr(events,"time");ev<-attr(events,"event")
  e<-events[events[[ev]]==event_name,,drop=FALSE]
  kx<-do.call(paste,c(x[ids],sep="\r"));ke<-do.call(paste,c(e[eid],sep="\r"))
  m<-match(kx,ke);x[[output]]<-as.numeric(x[[sp$time]])-as.numeric(e[[etm]])[m];x
}

#' Inspect missing longitudinal values
#' @param x `pheno_series`.
#' @return Tibble.
#' @export
#' @examples
#' d<-data.frame(plant=1,day=1:3,trait="a",value=c(1,NA,3))
#' s<-pheno_series(d,"plant","day","trait","value")
#' pheno_missing_time(s)
#' pheno_missing_time(pheno_series(transform(d,value=c(NA,NA,3)),"plant","day","trait","value"))
#' nrow(pheno_missing_time(s))
pheno_missing_time <- function(x){
  if(!inherits(x,"pheno_series"))stop("x must be pheno_series.",call.=FALSE)
  sp<-attr(x,"pheno_series_columns");m<-is.na(x[[sp$value]])
  q<-sp$qc
  tibble::tibble(row=which(m),time=x[[sp$time]][m],
    reason=if(!is.null(q)&&q%in%names(x))as.character(x[[q]][m])else"missing_value")
}

#' Build temporal validation splits
#' @param data Data frame.
#' @param subject Subject column.
#' @param time Time column.
#' @param mode `leave_subject_out`, `leave_time_out`, or `forward`.
#' @return List of train/test index splits.
#' @export
#' @examples
#' d<-data.frame(plant=rep(1:3,each=4),day=rep(1:4,3))
#' pheno_time_validate_model(d,"plant","day","leave_subject_out")
#' pheno_time_validate_model(d,"plant","day","leave_time_out")
#' pheno_time_validate_model(d,"plant","day","forward")
pheno_time_validate_model <- function(data,subject,time,
  mode=c("leave_subject_out","leave_time_out","forward")){
  mode<-match.arg(mode);out<-list()
  if(mode=="leave_subject_out"){
    u<-unique(data[[subject]])
    for(i in seq_along(u))out[[i]]<-list(train=which(data[[subject]]!=u[i]),
      test=which(data[[subject]]==u[i]),label=as.character(u[i]))
  } else if(mode=="leave_time_out"){
    u<-sort(unique(data[[time]]))
    for(i in seq_along(u))out[[i]]<-list(train=which(data[[time]]!=u[i]),
      test=which(data[[time]]==u[i]),label=as.character(u[i]))
  } else {
    u<-sort(unique(data[[time]]))
    for(i in 2:length(u))out[[i-1L]]<-list(train=which(data[[time]]<u[i]),
      test=which(data[[time]]==u[i]),label=as.character(u[i]))
  }
  out
}

#' Distance between two aligned trajectories
#' @param x,y Numeric trajectories.
#' @param method `euclidean`, `correlation`, or `derivative`.
#' @return Numeric scalar.
#' @export
#' @examples
#' pheno_curve_distance(1:5,1:5)
#' pheno_curve_distance(1:5,5:1,"correlation")
#' pheno_curve_distance(c(1,2,4,7),c(1,3,5,7),"derivative")
pheno_curve_distance <- function(x,y,method=c("euclidean","correlation","derivative")){
  method<-match.arg(method);x<-as.numeric(x);y<-as.numeric(y)
  if(method=="euclidean")sqrt(sum((x-y)^2,na.rm=TRUE))
  else if(method=="correlation")1-stats::cor(x,y,use="complete.obs")
  else sqrt(sum((diff(x)-diff(y))^2,na.rm=TRUE))
}
