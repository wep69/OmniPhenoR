# Instance segmentation ----------------------------------------------------

.pheno_bbox_from_mask <- function(m) {
  ij <- which(as.matrix(m)!=0,arr.ind=TRUE)
  if(!nrow(ij)) return(c(xmin=NA_real_,ymin=NA_real_,xmax=NA_real_,ymax=NA_real_))
  c(xmin=min(ij[,2])-1,ymin=min(ij[,1])-1,xmax=max(ij[,2]),ymax=max(ij[,1]))
}

#' Create canonical instance-segmentation output
#'
#' @param masks List of logical/binary matrices.
#' @param classes Class label per mask.
#' @param confidence Confidence per mask.
#' @param image_id Optional image identifier.
#' @param engine Backend label.
#' @param model_id Optional model identifier.
#' @param provenance Provenance list.
#' @param image_size Optional `c(height, width)` used when `masks` is empty.
#' @return `pheno_instances` object.
#' @export
#' @examples
#' m1 <- matrix(FALSE,20,20); m1[2:8,3:10] <- TRUE
#' m2 <- matrix(FALSE,20,20); m2[11:18,12:19] <- TRUE
#' pheno_instances(list(m1,m2),classes=c("leaf","leaf"),confidence=c(.9,.8))
#' pheno_instances(list(m1),image_id="plant1")
#' pheno_instances(list(), image_id="plant_without_objects", image_size=c(20,20))
pheno_instances <- function(masks,classes=NULL,confidence=NULL,image_id=NULL,engine="native",
                            model_id=NULL,provenance=list(),image_size=NULL) {
  if(!is.list(masks))masks<-list(masks);n<-length(masks)
  if(!n){
    dat<-data.frame(object_id=integer(),class=character(),confidence=numeric(),
                    xmin=numeric(),ymin=numeric(),xmax=numeric(),ymax=numeric(),
                    area_px=numeric(),centroid_x=numeric(),centroid_y=numeric(),
                    stringsAsFactors=FALSE)
    return(structure(list(data=tibble::as_tibble(dat),masks=list(),image_id=image_id,
      engine=engine,model_id=model_id,image_size=image_size,
      provenance=c(provenance,list(created=format(Sys.time(),tz="UTC",usetz=TRUE)))),
      class="pheno_instances"))
  }
  dims<-lapply(masks,dim);if(any(vapply(dims,is.null,logical(1)))||length(unique(vapply(dims,function(z) paste(z,collapse="x"),character(1))))>1)stop("All instance masks must be matrices with identical dimensions.",call.=FALSE)
  masks<-lapply(masks,function(m){z<-as.matrix(m)!=0;z[is.na(z)]<-FALSE;z})
  classes<-classes %||% rep("object",n);confidence<-confidence %||% rep(NA_real_,n)
  if(length(classes)!=n||length(confidence)!=n)stop("classes and confidence must align with masks.",call.=FALSE)
  boxes<-t(vapply(masks,.pheno_bbox_from_mask,numeric(4)))
  dat<-data.frame(object_id=seq_len(n),class=as.character(classes),confidence=as.numeric(confidence),boxes,stringsAsFactors=FALSE)
  dat$area_px<-vapply(masks,sum,numeric(1));dat$centroid_x<-vapply(masks,function(m){ij<-which(m,arr.ind=TRUE);if(nrow(ij))mean(ij[,2])else NA_real_},numeric(1));dat$centroid_y<-vapply(masks,function(m){ij<-which(m,arr.ind=TRUE);if(nrow(ij))mean(ij[,1])else NA_real_},numeric(1))
  structure(list(data=tibble::as_tibble(dat),masks=masks,image_id=image_id,engine=engine,model_id=model_id,image_size=dims[[1]],provenance=c(provenance,list(created=format(Sys.time(),tz="UTC",usetz=TRUE)))),class="pheno_instances")
}

#' @rdname pheno-print-core
#' @export
print.pheno_instances <- function(x,...) {
  cat("<pheno_instances>\n  instances:",length(x$masks),"\n  engine:",x$engine,"\n")
  if(length(x$masks))cat("  image:",paste(x$image_size,collapse=" x "),"\n")
  invisible(x)
}

.pheno_normalize_instance_output <- function(out,image_id=NULL,engine="function") {
  if(inherits(out,"pheno_instances"))return(out)
  if(is.list(out)&&!is.null(out$masks))return(pheno_instances(out$masks,classes=out$classes %||% NULL,confidence=out$confidence %||% NULL,image_id=image_id,engine=engine,model_id=out$model_id %||% NULL,provenance=out$provenance %||% list()))
  stop("Instance adapter must return pheno_instances or a list containing masks.",call.=FALSE)
}

.pheno_yolo_instances <- function(x,model,confidence=.25,iou=.45,classes=NULL,device="auto",image_id=NULL,...) {
  if(!.pheno_pkg_available("reticulate"))stop("reticulate is required for the Ultralytics backend.",call.=FALSE)
  if(!is.character(x)||length(x)!=1L||!file.exists(x))stop("The Ultralytics instance adapter currently requires an existing image path.",call.=FALSE)
  if(!isTRUE(tryCatch(reticulate::py_module_available("ultralytics"),error=function(e)FALSE)))stop("Python module 'ultralytics' is unavailable.",call.=FALSE)
  ul<-reticulate::import("ultralytics",delay_load=FALSE);mdl<-ul$YOLO(model);args<-list(source=normalizePath(x,winslash="/",mustWork=TRUE),conf=confidence,iou=iou,verbose=FALSE);if(!identical(device,"auto"))args$device<-device
  res<-do.call(mdl$predict,c(args,list(...)));r<-res[[1]]
  if(is.null(r$masks)){
    ishape<-tryCatch(as.integer(reticulate::py_to_r(r$orig_shape)),error=function(e)NULL)
    return(pheno_instances(list(),image_id=image_id,engine="ultralytics_yolo",model_id=model,
      image_size=ishape,provenance=list(license="AGPL-3.0 or Ultralytics Enterprise; verify intended use")))
  }
  arr<-reticulate::py_to_r(r$masks$data$cpu()$numpy());d<-dim(arr);if(length(d)!=3L)stop("Unexpected Ultralytics mask dimensions.",call.=FALSE)
  masks<-lapply(seq_len(d[1]),function(i)as.matrix(arr[i,,])>=.5);boxes<-r$boxes;conf<-as.numeric(reticulate::py_to_r(boxes$conf$cpu()$numpy()));cls<-as.integer(reticulate::py_to_r(boxes$cls$cpu()$numpy()));nm<-tryCatch(reticulate::py_to_r(r$names),error=function(e)NULL);lab<-vapply(cls,function(k).pheno_class_name(nm,k),character(1))
  if(!is.null(classes)){keep<-lab%in%classes;masks<-masks[keep];conf<-conf[keep];lab<-lab[keep]}
  pheno_instances(masks,classes=lab,confidence=conf,image_id=image_id,engine="ultralytics_yolo",model_id=model,provenance=list(license="AGPL-3.0 or Ultralytics Enterprise; verify intended use"))
}

#' Instance segmentation through canonical adapters
#'
#' @param x Image object/path.
#' @param model Function adapter or optional YOLO segmentation model.
#' @param engine `auto`, `function`, or `yolo`.
#' @param confidence Detection confidence.
#' @param iou IoU setting for backend NMS.
#' @param classes Optional retained classes.
#' @param device Device label.
#' @param image_id Optional image identifier.
#' @param ... Backend-specific arguments.
#' @return `pheno_instances`.
#' @export
#' @references
#' He K, Gkioxari G, Dollar P, Girshick R (2017). Mask R-CNN. ICCV.
#' \doi{10.1109/ICCV.2017.322}.
#' @examples
#' mock <- function(z) {
#'   m<-matrix(FALSE,20,20);m[3:12,4:13]<-TRUE
#'   list(masks=list(m),classes="leaf",confidence=.9)
#' }
#' pheno_segment_instances(matrix(0,20,20),mock)
#' pheno_segment_instances(matrix(0,20,20),model=mock,engine="auto",image_id="p1")
pheno_segment_instances <- function(x,model,engine=c("auto","function","yolo"),confidence=.25,iou=.45,classes=NULL,device="auto",image_id=NULL,...) {
  engine<-match.arg(engine);if(engine=="auto")engine<-if(is.function(model)||inherits(model,"pheno_python_model_adapter"))"function"else"yolo";if(inherits(model,"pheno_python_model_adapter"))model<-model$predict
  if(engine=="function"){if(!is.function(model))stop("Function engine requires a function adapter.",call.=FALSE);return(.pheno_normalize_instance_output(model(x,...),image_id=image_id,engine="function"))}
  .pheno_yolo_instances(x,model,confidence,iou,classes,device,image_id,...)
}

.pheno_mask_iou <- function(a,b){a<-as.matrix(a)!=0;b<-as.matrix(b)!=0;if(!identical(dim(a),dim(b)))stop("mask dimensions differ.",call.=FALSE);den<-sum(a|b);if(!den)0 else sum(a&b)/den}

#' Merge overlapping instance predictions
#' @param ... `pheno_instances` objects.
#' @param iou_threshold Mask-IoU suppression threshold.
#' @param class_aware Suppress only within classes.
#' @return Merged `pheno_instances`.
#' @export
#' @examples
#' m<-matrix(FALSE,20,20);m[2:10,2:10]<-TRUE
#' a<-pheno_instances(list(m),"leaf",.9); b<-pheno_instances(list(m),"leaf",.8)
#' pheno_merge_instances(a,b)
pheno_merge_instances <- function(...,iou_threshold=.5,class_aware=TRUE){xs<-list(...);if(!length(xs))stop("Supply instances.",call.=FALSE);if(any(!vapply(xs,inherits,logical(1),"pheno_instances")))stop("All inputs must be pheno_instances.",call.=FALSE);masks<-unlist(lapply(xs,function(z)z$masks),recursive=FALSE);if(!length(masks))return(pheno_instances(list(),engine="merged",image_size=xs[[1]]$image_size,provenance=list(iou_threshold=iou_threshold,class_aware=class_aware)));dat<-do.call(rbind,lapply(xs,function(z)as.data.frame(z$data)));ord<-order(dat$confidence,decreasing=TRUE,na.last=TRUE);dat<-dat[ord,,drop=FALSE];masks<-masks[ord];keep<-rep(TRUE,length(masks));for(i in seq_along(masks))if(keep[i]&&i<length(masks))for(j in (i+1L):length(masks))if(keep[j]&&(!class_aware||dat$class[i]==dat$class[j])&&.pheno_mask_iou(masks[[i]],masks[[j]])>=iou_threshold)keep[j]<-FALSE;pheno_instances(masks[keep],dat$class[keep],dat$confidence[keep],engine="merged",provenance=list(iou_threshold=iou_threshold,class_aware=class_aware))}

#' Quantify disease severity within detected leaf instances
#'
#' @param leaf_instances `pheno_instances` representing leaves.
#' @param lesion_instances Optional lesion instances.
#' @param lesion_model Optional function used to segment lesions inside each leaf.
#' @param ... Passed to `lesion_model`.
#' @return A tibble with leaf-level area and lesion severity.
#' @export
#' @examples
#' leaf<-matrix(FALSE,30,30);leaf[3:25,4:26]<-TRUE;les<-matrix(FALSE,30,30);les[10:15,12:18]<-TRUE
#' pheno_disease_instances(pheno_instances(list(leaf),"leaf",1),
#'     pheno_instances(list(les),"lesion",1))
#' pheno_disease_instances(pheno_instances(list(leaf),"leaf",1),
#'     lesion_model=function(m){z<-matrix(FALSE,nrow(m),ncol(m));z[10:12,10:12]<-TRUE;z})
pheno_disease_instances <- function(leaf_instances,lesion_instances=NULL,lesion_model=NULL,...) {
  if(!inherits(leaf_instances,"pheno_instances"))stop("leaf_instances must be pheno_instances.",call.=FALSE)
  lesions<-if(!is.null(lesion_instances)){if(!inherits(lesion_instances,"pheno_instances"))stop("lesion_instances must be pheno_instances.",call.=FALSE);lesion_instances$masks}else NULL
  rows<-lapply(seq_along(leaf_instances$masks),function(i){leaf<-leaf_instances$masks[[i]];if(!is.null(lesion_model)){lm<-lesion_model(leaf,...);if(inherits(lm,"pheno_prediction"))lm<-lm$mask;lesion_union<-as.matrix(lm)!=0}else if(length(lesions)){over<-vapply(lesions,function(m)sum(m&leaf)>0,logical(1));lesion_union<-if(any(over))Reduce(`|`,lapply(lesions[over],function(m)m&leaf))else matrix(FALSE,nrow(leaf),ncol(leaf))}else lesion_union<-matrix(FALSE,nrow(leaf),ncol(leaf));la<-sum(leaf);da<-sum(lesion_union&leaf);tibble::tibble(object_id=leaf_instances$data$object_id[i],class=leaf_instances$data$class[i],leaf_area_px=la,lesion_area_px=da,severity_percent=if(la)100*da/la else NA_real_)})
  do.call(rbind,rows)
}
