# Functional trajectories and environment --------------------------------

#' Convert longitudinal measurements to a functional trajectory object
#'
#' @param data Long-form data frame or `pheno_series`.
#' @param id Subject identifier.
#' @param time Time column.
#' @param value Value column.
#' @param grid Common numeric grid; defaults to sorted unique observed times.
#' @param method Interpolation method passed conceptually to `approx`; currently
#'   `"linear"` or `"nearest"`.
#' @return A `pheno_functional` object with subject-by-time matrix.
#' @export
#' @references
#' Ramsay JO, Silverman BW (2005). *Functional Data Analysis*, 2nd ed.
#' \doi{10.1007/b98888}.
#' @examples
#' d <- subset(pheno_data("growth_series"), trait == "leaf_area")
#' f1 <- pheno_functional(d,"plant_id","day","value"); dim(f1$matrix)
#' f2 <- pheno_functional(d,"plant_id","day","value",grid=seq(0,28,by=2))
#' f3 <- pheno_functional(d,"plant_id","day","value",grid=seq(0,28,by=7),method="nearest")
pheno_functional <- function(data,id,time,value,grid=NULL,method=c("linear","nearest")) {
  method<-match.arg(method);if(!is.data.frame(data))stop("data must be a data frame.",call.=FALSE)
  ids<-unique(as.character(data[[id]]));tt<-as.numeric(data[[time]]);if(is.null(grid))grid<-sort(unique(tt));mat<-matrix(NA_real_,length(ids),length(grid),dimnames=list(ids,as.character(grid)))
  for(i in seq_along(ids)){z<-data[as.character(data[[id]])==ids[i],,drop=FALSE];t<-as.numeric(z[[time]]);y<-z[[value]];o<-order(t);t<-t[o];y<-y[o];if(method=="linear")mat[i,]<-stats::approx(t,y,xout=grid,rule=1,ties=mean)$y else mat[i,]<-vapply(grid,function(g)y[which.min(abs(t-g))],numeric(1))}
  structure(list(matrix=mat,grid=grid,id=id,time=time,value=value,method=method),class="pheno_functional")
}

#' @rdname pheno-print-core
#' @export
print.pheno_functional <- function(x,...) {cat("<pheno_functional>\n  subjects:",nrow(x$matrix),"\n  grid points:",ncol(x$matrix),"\n");invisible(x)}

#' Functional principal components of phenotype trajectories
#'
#' @param x A `pheno_functional` object.
#' @param ncomp Number of components to retain.
#' @param center Center trajectories.
#' @param scale. Scale grid columns before PCA.
#' @return A `pheno_fpca` object containing scores, loadings and explained variance.
#' @export
#' @references
#' Yao F, Mueller HG, Wang JL (2005). JASA 100:577-590.
#' \doi{10.1198/016214504000001745}.
#' @examples
#' d <- subset(pheno_data("growth_series"), trait == "leaf_area")
#' f <- pheno_functional(d,"plant_id","day","value")
#' pheno_fpca(f,ncomp=2)
#' pheno_fpca(f,ncomp=3,scale.=TRUE)
#' head(pheno_fpca(f,ncomp=2)$scores)
pheno_fpca <- function(x,ncomp=3L,center=TRUE,scale.=FALSE) {
  if(!inherits(x,"pheno_functional"))stop("x must be a pheno_functional.",call.=FALSE);m<-x$matrix
  for(j in seq_len(ncol(m))){miss<-is.na(m[,j]);if(any(miss))m[miss,j]<-mean(m[,j],na.rm=TRUE)}
  if(any(!is.finite(m)))stop("Functional matrix contains unresolved missing values.",call.=FALSE)
  p<-stats::prcomp(m,center=center,scale.=scale.);k<-min(as.integer(ncomp),ncol(p$x));ev<-p$sdev^2/sum(p$sdev^2)
  structure(list(scores=tibble::as_tibble(data.frame(id=rownames(m),p$x[,seq_len(k),drop=FALSE])),loadings=p$rotation[,seq_len(k),drop=FALSE],explained=ev[seq_len(k)],grid=x$grid,prcomp=p),class="pheno_fpca")
}

#' Cluster longitudinal trajectories
#'
#' @param x A `pheno_functional` or `pheno_fpca` object.
#' @param centers Number of clusters.
#' @param representation `"fpca"` or `"matrix"`.
#' @param ncomp Number of FPCA scores used when representation is `"fpca"`.
#' @param seed Random seed for k-means.
#' @return A tibble of subject cluster assignments.
#' @export
#' @examples
#' d <- subset(pheno_data("growth_series"), trait == "leaf_area")
#' f <- pheno_functional(d,"plant_id","day","value")
#' pheno_trajectory_cluster(f,centers=2)
#' pheno_trajectory_cluster(f,centers=3,ncomp=2,seed=9)
#' pheno_trajectory_cluster(pheno_fpca(f,2),centers=2)
pheno_trajectory_cluster <- function(x,centers=2L,representation=c("fpca","matrix"),ncomp=3L,seed=123) {
  representation<-match.arg(representation)
  if(inherits(x,"pheno_fpca")){dat<-as.data.frame(x$scores);ids<-dat$id;mat<-as.matrix(dat[setdiff(names(dat),"id")])}
  else if(inherits(x,"pheno_functional")){ids<-rownames(x$matrix);if(representation=="fpca"){fp<-pheno_fpca(x,ncomp);dat<-as.data.frame(fp$scores);mat<-as.matrix(dat[setdiff(names(dat),"id")])}else{mat<-x$matrix;for(j in seq_len(ncol(mat))){miss<-is.na(mat[,j]);if(any(miss))mat[miss,j]<-mean(mat[,j],na.rm=TRUE)}}}
  else stop("x must be pheno_functional or pheno_fpca.",call.=FALSE)
  set.seed(seed);km<-stats::kmeans(mat,centers=as.integer(centers));tibble::tibble(id=ids,cluster=km$cluster)
}

#' Correlate longitudinal phenotypes while preserving subject structure
#'
#' @param data Long-form data frame.
#' @param id Subject identifier.
#' @param time Time column.
#' @param trait Trait column.
#' @param value Numeric value column.
#' @param trait_x First trait.
#' @param trait_y Second trait.
#' @param lag Time lag applied to the second trait.
#' @param within Center values within subjects before correlation.
#' @param method Correlation method.
#' @return A one-row tibble with correlation and matched sample size.
#' @export
#' @examples
#' d <- pheno_data("growth_series")
#' pheno_time_cor(d,"plant_id","day","trait","value","leaf_area","green_fraction")
#' pheno_time_cor(d,"plant_id","day","trait","value","leaf_area","green_fraction",lag=7)
#' pheno_time_cor(
#'   d, "plant_id", "day", "trait", "value",
#'   "leaf_area", "green_fraction", within = FALSE, method = "spearman"
#' )
pheno_time_cor <- function(data,id,time,trait,value,trait_x,trait_y,lag=0,within=TRUE,method=c("pearson","spearman","kendall")) {
  method<-match.arg(method);a<-data[data[[trait]]==trait_x,c(id,time,value)];b<-data[data[[trait]]==trait_y,c(id,time,value)];names(a)<-c("id","time","x");names(b)<-c("id","time","y");b$time<-b$time-lag;z<-merge(a,b,by=c("id","time"));if(within){z$x<-z$x-stats::ave(z$x,z$id,FUN=function(v)mean(v,na.rm=TRUE));z$y<-z$y-stats::ave(z$y,z$id,FUN=function(v)mean(v,na.rm=TRUE))};tibble::tibble(trait_x=trait_x,trait_y=trait_y,lag=lag,within=within,n=nrow(z),correlation=stats::cor(z$x,z$y,use="complete.obs",method=method),method=method)
}

#' Join phenotype observations with environmental records
#'
#' @param phenotypes Phenotype data frame.
#' @param weather Environmental/weather data frame.
#' @param pheno_time Phenotype time column.
#' @param weather_time Weather time column.
#' @param by Additional exact join keys, such as environment.
#' @param method `"exact"` or `"nearest"`.
#' @param tolerance Maximum nearest-time difference; `Inf` by default.
#' @return Joined data frame with weather columns.
#' @export
#' @examples
#' p <- subset(pheno_data("growth_series"), trait=="leaf_area")
#' w <- pheno_data("weather_series")
#' pheno_weather_join(p,w,"day","day",by="environment")
#' pheno_weather_join(p,w,"day","day",by="environment",method="nearest")
#' head(pheno_weather_join(p,w,"day","day",by="environment",tolerance=1))
pheno_weather_join <- function(phenotypes,weather,pheno_time,weather_time,by=NULL,method=c("exact","nearest"),tolerance=Inf) {
  method<-match.arg(method)
  if(method=="exact"){byx<-c(by,pheno_time);byy<-c(by,weather_time);return(merge(phenotypes,weather,by.x=byx,by.y=byy,all.x=TRUE,sort=FALSE))}
  out<-phenotypes;extra<-setdiff(names(weather),c(by,weather_time));for(v in extra)out[[v]]<-weather[[v]][rep(NA_integer_, nrow(out))]
  for(i in seq_len(nrow(phenotypes))){cand<-rep(TRUE,nrow(weather));for(k in by)cand<-cand & as.character(weather[[k]])==as.character(phenotypes[[k]][i]);jj<-which(cand);if(!length(jj))next;dif<-abs(as.numeric(weather[[weather_time]][jj])-as.numeric(phenotypes[[pheno_time]][i]));j<-jj[which.min(dif)];if(min(dif)<=tolerance)for(v in extra)out[[v]][i]<-weather[[v]][j]}
  out
}

#' Aggregate environmental exposure over a preceding time window
#'
#' @param weather Environmental data frame.
#' @param time Time column.
#' @param variables Numeric variables to summarize.
#' @param window Width of the preceding window in time units.
#' @param by Optional grouping columns.
#' @param functions Named summary functions among `mean`, `sum`, `max`, `min`.
#' @return Data frame with rolling environmental summaries.
#' @export
#' @examples
#' w <- pheno_data("weather_series")
#' pheno_environment_window(w,"day",c("tmean","rain"),window=7)
#' pheno_environment_window(w,"day","vpd",window=5,by="environment",functions=c("mean","max"))
#' tail(pheno_environment_window(w,"day",c("rain","soil_moisture"),window=3),3)
pheno_environment_window <- function(weather,time,variables,window=7,by=NULL,functions=c("mean","sum","max")) {
  allowed<-c("mean","sum","max","min");if(any(!functions%in%allowed))stop("Unknown summary function.",call.=FALSE);if(any(!variables %in% names(weather)))stop("Environmental variables not found.",call.=FALSE);if(any(!vapply(weather[variables],is.numeric,logical(1))))stop("Environmental variables must be numeric.",call.=FALSE);out<-weather;t<-as.numeric(weather[[time]])
  for(v in variables)for(fn in functions){nm<-paste(v,fn,paste0("w",window),sep="_");out[[nm]]<-NA_real_}
  for(i in seq_len(nrow(weather))){cand<-t<=t[i]&t>=(t[i]-window);if(length(by))for(k in by)cand<-cand&as.character(weather[[k]])==as.character(weather[[k]][i]);for(v in variables)for(fn in functions){nm<-paste(v,fn,paste0("w",window),sep="_");z<-weather[[v]][cand];out[[nm]][i]<-switch(fn,mean=mean(z,na.rm=TRUE),sum=sum(z,na.rm=TRUE),max=max(z,na.rm=TRUE),min=min(z,na.rm=TRUE))}}
  out
}
