#' Describe a built-in phenotyping workflow
#'
#' Built-in workflows are transparent presets, not opaque automated decisions.
#' Each preset returns ordered operations and defaults so they can be inspected
#' or modified before execution. Version 0.2.0 adds a model-ready leaf-health
#' workflow while keeping all 0.1.0 presets unchanged in meaning.
#'
#' @param name Built-in workflow name.
#' @return A `pheno_workflow` list.
#' @export
#' @examples
#' pheno_workflow("leaf_area")
#' pheno_workflow("leaf_health")
#' pheno_workflow("leaf_health_dl")
pheno_workflow <- function(name=c("leaf_area","leaf_health","leaf_texture","canopy_rgb","leaf_health_dl")) {
  name<-match.arg(name)
  steps<-switch(name,
    leaf_area=list(segment=list(index="ExG",threshold="otsu",min_size=50),morphology=list()),
    leaf_health=list(segment=list(index="ExG",threshold="otsu",min_size=50),rgb=list(indices=c("ExG","NGRDI","GLI","VARI","TGI")),disease=list(lesion_index="ExR"),texture=list(methods=c("first_order","glcm","lbp"))),
    leaf_texture=list(segment=list(index="ExG",threshold="otsu",min_size=50),texture=list(methods=c("first_order","glcm","glrlm","lbp","hog","gabor","dwt","laws","fft"),levels=32)),
    canopy_rgb=list(rgb=list(indices=c("ExG","NGRDI","GLI","VARI","RGBVI","MGRVI","TGI")),segment=list(index="ExG",threshold="otsu",min_size=20)),
    leaf_health_dl=list(segment=list(engine="auto",return="prediction",threshold=.5),rgb=list(indices=c("ExG","NGRDI","GLI","VARI","TGI")),texture=list(methods=c("first_order","glcm","lbp")),uncertainty=list(method="entropy"))
  )
  structure(list(name=name,steps=steps,version="0.2.0"),class="pheno_workflow")
}

#' @rdname pheno-print-core
#' @export
print.pheno_workflow <- function(x,...) {cat("<pheno_workflow>",x$name,"\n  steps:",paste(names(x$steps),collapse=" -> "),"\n  version:",x$version,"\n");invisible(x)}

#' Run a transparent built-in phenotyping pipeline
#'
#' Executes a workflow on an in-memory image. Results remain separate so users
#' can inspect masks, probabilities, uncertainty, thresholds, and texture
#' settings. For `leaf_health_dl`, provide a model through `model=` or an
#' override of the segmentation step.
#'
#' @param x RGB image.
#' @param workflow Workflow name or object from `pheno_workflow()`.
#' @param overrides Named list replacing step parameters.
#' @param model Optional model supplied to model-ready segmentation presets.
#' @return A `pheno_pipeline` object.
#' @export
#' @examples
#' p1 <- pheno_pipeline(pheno_data("leaf_rgb"),"leaf_area"); p1$results$morphology
#' p2 <- pheno_pipeline(pheno_data("leaf_rgb"),"leaf_health"); names(p2$results)
#' mock <- function(z) matrix(.8,dim(z)[1],dim(z)[2])
#' p3 <- pheno_pipeline(pheno_data("leaf_rgb"),"leaf_health_dl",model=mock); names(p3$results)
pheno_pipeline <- function(x,workflow="leaf_health",overrides=list(),model=NULL) {
  wf<-if(inherits(workflow,"pheno_workflow"))workflow else pheno_workflow(workflow)
  st<-wf$steps
  for(nm in intersect(names(overrides),names(st))) st[[nm]]<-utils::modifyList(st[[nm]],overrides[[nm]])
  res<-list();mask<-NULL;prediction<-NULL
  if("rgb"%in%names(st)) res$rgb<-do.call(pheno_rgb_indices,c(list(x=x),st$rgb))
  if("segment"%in%names(st)){
    segargs<-st$segment
    if(!is.null(model)&&is.null(segargs$model))segargs$model<-model
    if(identical(segargs$return %||% "mask","prediction")){
      prediction<-do.call(pheno_segment,c(list(x=x),segargs));res$prediction<-prediction;mask<-prediction$mask;res$mask<-mask;res$cover_fraction<-if(is.logical(mask))mean(mask) else NA_real_
    } else {mask<-do.call(pheno_segment,c(list(x=x),segargs));res$mask<-mask;res$cover_fraction<-mean(mask)}
  }
  if("morphology"%in%names(st)) res$morphology<-do.call(pheno_morphology,c(list(mask=mask),st$morphology))
  if("disease"%in%names(st)) res$disease<-do.call(pheno_disease,c(list(x=x,leaf_mask=mask),st$disease))
  if("texture"%in%names(st)) res$texture<-do.call(pheno_texture,c(list(x=x,mask=if(is.logical(mask))mask else NULL),st$texture))
  if("uncertainty"%in%names(st)&&!is.null(prediction)) res$uncertainty<-do.call(pheno_uncertainty,c(list(probability=prediction$probability),st$uncertainty))
  structure(list(workflow=wf$name,results=res,settings=st,audit=pheno_audit()),class="pheno_pipeline")
}

#' @rdname pheno-print-core
#' @export
print.pheno_pipeline <- function(x,...) {cat("<pheno_pipeline>",x$workflow,"\n  results:",paste(names(x$results),collapse=", "),"\n");invisible(x)}

#' Summarize RGB indices over a region of interest
#'
#' @param x RGB input.
#' @param indices Index names.
#' @param mask Optional logical matrix for array inputs.
#' @return A tibble with mean, SD, median, and selected quantiles per index.
#' @export
#' @examples
#' pheno_rgb_summary(pheno_data("leaf_rgb"),c("ExG","NGRDI","GLI"))
#' pheno_rgb_summary(pheno_data("leaf_rgb"),c("VARI","TGI"),mask=pheno_data("leaf_mask"))
#' pheno_rgb_summary(data.frame(R=c(20,50,70),G=c(60,90,80),B=c(10,20,30)),c("ExG","RGBVI"))
pheno_rgb_summary <- function(x,indices=c("ExG","NGRDI","GLI","VARI","TGI"),mask=NULL) {
  z<-pheno_rgb_indices(x,indices)
  if(is.array(z)&&length(dim(z))==3L){
    rows<-lapply(seq_len(dim(z)[3]),function(k){v<-z[,,k];if(!is.null(mask))v<-v[as.matrix(mask)!=0];v<-v[is.finite(v)];q<-stats::quantile(v,c(.05,.95),names=FALSE);data.frame(index=dimnames(z)[[3]][k],n=length(v),mean=mean(v),sd=stats::sd(v),median=stats::median(v),q05=q[1],q95=q[2])})
  } else if(is.data.frame(z)) {
    rows<-lapply(names(z),function(nm){v<-z[[nm]];v<-v[is.finite(v)];q<-stats::quantile(v,c(.05,.95),names=FALSE);data.frame(index=nm,n=length(v),mean=mean(v),sd=stats::sd(v),median=stats::median(v),q05=q[1],q95=q[2])})
  } else if(inherits(z,"SpatRaster")) {
    rows<-lapply(names(z),function(nm){v<-terra::values(z[[nm]],mat=FALSE);v<-v[is.finite(v)];q<-stats::quantile(v,c(.05,.95),names=FALSE);data.frame(index=nm,n=length(v),mean=mean(v),sd=stats::sd(v),median=stats::median(v),q05=q[1],q95=q[2])})
  } else stop("Unsupported summarized representation.",call.=FALSE)
  tibble::as_tibble(do.call(rbind,rows))
}
