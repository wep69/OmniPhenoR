# Coordinates, bounding boxes, and object detection -----------------------

#' Convert or validate bounding boxes
#'
#' @param boxes Data frame/matrix with `xmin`, `ymin`, `xmax`, `ymax`.
#' @param from `pixel` or `normalized` coordinates.
#' @param to `pixel` or `normalized` coordinates.
#' @param width Image width in pixels.
#' @param height Image height in pixels.
#' @param clip Clip coordinates to valid image bounds.
#' @return A tibble with converted boxes.
#' @export
#' @examples
#' b <- data.frame(xmin=10,ymin=20,xmax=50,ymax=60)
#' pheno_bbox(b, "pixel", "normalized", 100, 100)
#' pheno_bbox(pheno_bbox(b,"pixel","normalized",100,100), "normalized","pixel",100,100)
#' pheno_bbox(data.frame(xmin=-2,ymin=0,xmax=110,ymax=90), width=100,height=100,clip=TRUE)
pheno_bbox <- function(boxes, from=c("pixel","normalized"), to=c("pixel","normalized"),
                       width, height, clip=TRUE) {
  from <- match.arg(from); to <- match.arg(to); z <- as.data.frame(boxes)
  need <- c("xmin","ymin","xmax","ymax")
  if (!all(need %in% names(z))) stop("boxes must contain xmin, ymin, xmax, ymax.", call.=FALSE)
  if (!is.finite(width) || !is.finite(height) || width <= 0 || height <= 0) stop("width and height must be positive.", call.=FALSE)
  z[need] <- lapply(z[need], as.numeric)
  if (from != to) {
    if (from == "pixel") { z$xmin <- z$xmin/width; z$xmax <- z$xmax/width; z$ymin <- z$ymin/height; z$ymax <- z$ymax/height }
    else { z$xmin <- z$xmin*width; z$xmax <- z$xmax*width; z$ymin <- z$ymin*height; z$ymax <- z$ymax*height }
  }
  if (isTRUE(clip)) {
    if (to == "pixel") {
      z$xmin <- pmin(pmax(z$xmin,0),width); z$xmax <- pmin(pmax(z$xmax,0),width)
      z$ymin <- pmin(pmax(z$ymin,0),height); z$ymax <- pmin(pmax(z$ymax,0),height)
    } else {
      for (nm in need) z[[nm]] <- pmin(pmax(z[[nm]],0),1)
    }
  }
  tibble::as_tibble(z)
}

#' Normalize image-coordinate metadata
#'
#' @param x A `pheno_detection` or bounding-box table.
#' @param width Image width.
#' @param height Image height.
#' @param to `pixel_xy` or `normalized_xy`.
#' @return Converted detection/table.
#' @export
#' @examples
#' d <- pheno_detection(
#'   data.frame(class="leaf",confidence=.9,xmin=10,ymin=10,xmax=40,ymax=50),
#'   image_size=c(100,100))
#' pheno_coordinates(d, 100, 100, "normalized_xy")
#' pheno_coordinates(d, 100, 100, "pixel_xy")
pheno_coordinates <- function(x, width, height, to=c("pixel_xy","normalized_xy")) {
  to <- match.arg(to); isdet <- inherits(x,"pheno_detection")
  from <- if (isdet && identical(x$coordinate_system,"normalized_xy")) "normalized" else "pixel"
  target <- if (to=="normalized_xy") "normalized" else "pixel"
  data <- if (isdet) x$data else as.data.frame(x)
  converted <- pheno_bbox(data, from=from, to=target, width=width, height=height)
  if (!isdet) return(converted)
  x$data <- converted; x$coordinate_system <- to; x$image_size <- c(height=height,width=width); x
}

#' Create a canonical object-detection result
#'
#' @param data Detection table with `class`, `confidence`, `xmin`, `ymin`, `xmax`, `ymax`.
#' @param image_size Optional `c(height, width)`.
#' @param image_id Optional image identifier.
#' @param engine Backend/engine label.
#' @param model_id Optional model identifier.
#' @param model_hash Optional model SHA-256.
#' @param coordinate_system `pixel_xy` or `normalized_xy`.
#' @param provenance Named provenance list.
#' @return A `pheno_detection` object.
#' @export
#' @examples
#' d <- data.frame(class=c("leaf","leaf"),confidence=c(.9,.8),
#'   xmin=c(1,20),ymin=c(2,10),xmax=c(15,35),ymax=c(18,30))
#' pheno_detection(d, image_size=c(40,40), image_id="plant1")
#' pheno_detection(d[1,], engine="function")
#' print(pheno_detection(d))
pheno_detection <- function(data, image_size=NULL, image_id=NULL, engine="native",
                            model_id=NULL, model_hash=NULL,
                            coordinate_system=c("pixel_xy","normalized_xy"), provenance=list()) {
  coordinate_system <- match.arg(coordinate_system); z <- as.data.frame(data, stringsAsFactors=FALSE)
  need <- c("class","confidence","xmin","ymin","xmax","ymax")
  if (!all(need %in% names(z))) stop("data must contain class, confidence, xmin, ymin, xmax, ymax.", call.=FALSE)
  z$class <- as.character(z$class); z$confidence <- as.numeric(z$confidence)
  for (nm in c("xmin","ymin","xmax","ymax")) z[[nm]] <- as.numeric(z[[nm]])
  if (any(!is.finite(as.matrix(z[c("confidence","xmin","ymin","xmax","ymax")])))) stop("Detection coordinates/confidence must be finite.", call.=FALSE)
  if (any(z$xmax < z$xmin) || any(z$ymax < z$ymin)) stop("Detection boxes must have xmax >= xmin and ymax >= ymin.", call.=FALSE)
  if (!"object_id" %in% names(z)) z$object_id <- seq_len(nrow(z))
  z$centroid_x <- (z$xmin+z$xmax)/2; z$centroid_y <- (z$ymin+z$ymax)/2
  z$bbox_width <- z$xmax-z$xmin; z$bbox_height <- z$ymax-z$ymin; z$bbox_area <- z$bbox_width*z$bbox_height
  structure(list(data=tibble::as_tibble(z), image_size=image_size, image_id=image_id,
                 engine=engine, model_id=model_id, model_hash=model_hash,
                 coordinate_system=coordinate_system,
                 provenance=c(provenance,list(created=format(Sys.time(),tz="UTC",usetz=TRUE)))),
            class="pheno_detection")
}

#' @rdname pheno-print-core
#' @export
print.pheno_detection <- function(x, ...) {
  cat("<pheno_detection>\n  objects:", nrow(x$data), "\n  engine:", x$engine, "\n")
  if (!is.null(x$image_id)) cat("  image:", x$image_id, "\n")
  if (nrow(x$data)) cat("  classes:", paste(sort(unique(x$data$class)), collapse=", "), "\n")
  invisible(x)
}

.pheno_iou_boxes <- function(a,b) {
  ix1 <- max(a$xmin,b$xmin); iy1 <- max(a$ymin,b$ymin); ix2 <- min(a$xmax,b$xmax); iy2 <- min(a$ymax,b$ymax)
  inter <- max(0,ix2-ix1)*max(0,iy2-iy1); aa <- max(0,a$xmax-a$xmin)*max(0,a$ymax-a$ymin); bb <- max(0,b$xmax-b$xmin)*max(0,b$ymax-b$ymin)
  den <- aa+bb-inter; if (den<=0) 0 else inter/den
}


.pheno_class_name <- function(names_object, class_id) {
  if (is.null(names_object)) return(as.character(class_id))
  a <- tryCatch(names_object[[as.character(class_id)]], error = function(e) NULL)
  if (is.null(a)) a <- tryCatch(names_object[[as.integer(class_id) + 1L]], error = function(e) NULL)
  as.character(a %||% class_id)
}

.pheno_normalize_detection_output <- function(out, image_id=NULL, engine="function", model_id=NULL, model_hash=NULL) {
  if (inherits(out,"pheno_detection")) return(out)
  if (is.data.frame(out) || is.matrix(out)) return(pheno_detection(out,image_id=image_id,engine=engine,model_id=model_id,model_hash=model_hash))
  if (is.list(out) && !is.null(out$data)) return(pheno_detection(out$data,image_id=image_id,engine=engine,model_id=model_id,model_hash=model_hash, provenance=out$provenance %||% list()))
  stop("Detection adapter must return pheno_detection or a compatible table.", call.=FALSE)
}

.pheno_yolo_detection <- function(x, model, confidence=.25, iou=.45, classes=NULL, device="auto", image_id=NULL, ...) {
  if (!.pheno_pkg_available("reticulate")) stop("reticulate is required for the Ultralytics backend.", call.=FALSE)
  if (!is.character(x) || length(x)!=1L || !file.exists(x)) stop("The Ultralytics adapter currently requires x to be an existing image path.", call.=FALSE)
  if (is.null(model) || !is.character(model) || length(model)!=1L) stop("Supply a local Ultralytics model/weights path or model name explicitly.", call.=FALSE)
  if (!isTRUE(tryCatch(reticulate::py_module_available("ultralytics"), error=function(e) FALSE))) stop("Python module 'ultralytics' is unavailable. OmniPhenoR will not install it automatically.", call.=FALSE)
  ul <- reticulate::import("ultralytics", delay_load=FALSE); mdl <- ul$YOLO(model)
  dev <- if (identical(device,"auto")) NULL else device
  args <- list(source=normalizePath(x,winslash="/",mustWork=TRUE), conf=confidence, iou=iou, verbose=FALSE)
  if (!is.null(dev)) args$device <- dev
  res <- do.call(mdl$predict, c(args,list(...))); r <- res[[1]]; boxes <- r$boxes
  if (is.null(boxes)) return(pheno_detection(data.frame(class=character(),confidence=numeric(),xmin=numeric(),ymin=numeric(),xmax=numeric(),ymax=numeric()), image_id=image_id, engine="ultralytics_yolo", model_id=model))
  xyxy <- reticulate::py_to_r(boxes$xyxy$cpu()$numpy())
  if (!length(xyxy)) return(pheno_detection(data.frame(class=character(),confidence=numeric(),xmin=numeric(),ymin=numeric(),xmax=numeric(),ymax=numeric()), image_id=image_id, engine="ultralytics_yolo", model_id=model))
  if (is.null(dim(xyxy))) xyxy <- matrix(as.numeric(xyxy), ncol = 4L, byrow = TRUE)
  conf <- as.numeric(reticulate::py_to_r(boxes$conf$cpu()$numpy())); cls <- as.integer(reticulate::py_to_r(boxes$cls$cpu()$numpy()))
  nm <- tryCatch(reticulate::py_to_r(r$names), error=function(e) NULL)
  lab <- vapply(cls, function(k) .pheno_class_name(nm, k), character(1))
  tab <- data.frame(class=lab,confidence=conf,xmin=xyxy[,1],ymin=xyxy[,2],xmax=xyxy[,3],ymax=xyxy[,4])
  if (!is.null(classes)) tab <- tab[tab$class %in% classes,,drop=FALSE]
  pheno_detection(tab,image_id=image_id,engine="ultralytics_yolo",model_id=model,
                  provenance=list(license="AGPL-3.0 or Ultralytics Enterprise; verify intended use", input_path=normalizePath(x,winslash="/")))
}

#' Detect plant objects through a canonical API
#'
#' Function adapters are fully testable without Python. The optional
#' `engine = "yolo"` adapter uses a user-supplied Ultralytics installation and
#' model; OmniPhenoR does not bundle or download Ultralytics weights.
#'
#' @param x Image object or image path.
#' @param model Function/adapter, model record, or local YOLO model identifier.
#' @param engine `auto`, `function`, or `yolo`.
#' @param confidence Minimum confidence.
#' @param iou NMS IoU setting passed to YOLO.
#' @param classes Optional retained classes.
#' @param device Device label.
#' @param image_id Optional image identifier.
#' @param ... Backend-specific arguments.
#' @return A `pheno_detection`.
#' @export
#' @references
#' Redmon J, Divvala S, Girshick R, Farhadi A (2016). You Only Look Once:
#' Unified, Real-Time Object Detection. CVPR:779-788. \doi{10.1109/CVPR.2016.91}.
#' @examples
#' mock <- function(z) data.frame(class="leaf",confidence=.95,xmin=5,ymin=5,xmax=40,ymax=30)
#' pheno_detect(pheno_data("leaf_rgb"), mock)
#' pheno_detect(pheno_data("leaf_rgb"), mock, confidence=.8, image_id="plant1")
#' pheno_detect(pheno_data("leaf_rgb"), model=mock, engine="auto")
pheno_detect <- function(x, model, engine=c("auto","function","yolo"), confidence=.25,
                         iou=.45, classes=NULL, device="auto", image_id=NULL, ...) {
  engine <- match.arg(engine)
  if (engine=="auto") engine <- if (is.function(model) || inherits(model,"pheno_python_model_adapter")) "function" else "yolo"
  if (inherits(model,"pheno_python_model_adapter")) model <- model$predict
  if (engine=="function") {
    if (!is.function(model)) stop("Function engine requires model to be a function/adapter.", call.=FALSE)
    out <- model(x, ...); d <- .pheno_normalize_detection_output(out,image_id=image_id,engine="function")
    if (nrow(d$data)) {
      d$data <- d$data[d$data$confidence>=confidence,,drop=FALSE]
      if (!is.null(classes)) d$data <- d$data[d$data$class %in% classes,,drop=FALSE]
    }
    return(d)
  }
  .pheno_yolo_detection(x,model,confidence=confidence,iou=iou,classes=classes,device=device,image_id=image_id,...)
}

#' Non-maximum suppression / merge for detections
#'
#' @param ... `pheno_detection` objects or compatible tables.
#' @param iou_threshold IoU above which lower-confidence boxes are suppressed.
#' @param class_aware Suppress only within the same class.
#' @return Merged `pheno_detection`.
#' @export
#' @examples
#' a <- pheno_detection(data.frame(class="leaf",confidence=.9,xmin=0,ymin=0,xmax=10,ymax=10))
#' b <- pheno_detection(data.frame(class="leaf",confidence=.8,xmin=1,ymin=1,xmax=11,ymax=11))
#' pheno_merge_detections(a,b)
pheno_merge_detections <- function(..., iou_threshold=.5, class_aware=TRUE) {
  xs <- list(...); if (!length(xs)) stop("Supply detections.",call.=FALSE)
  tabs <- lapply(xs,function(z) if(inherits(z,"pheno_detection")) as.data.frame(z$data) else as.data.frame(z))
  z <- do.call(rbind,tabs); if(!nrow(z)) return(pheno_detection(z))
  ord <- order(z$confidence,decreasing=TRUE); z<-z[ord,,drop=FALSE]
  suppressed <- rep(FALSE, nrow(z)); keep <- rep(FALSE, nrow(z))
  for(i in seq_len(nrow(z))){
    if(suppressed[i]) next
    keep[i] <- TRUE
    if(i==nrow(z)) next
    for(j in (i+1L):nrow(z)){
      if(suppressed[j]) next
      if(class_aware && z$class[i]!=z$class[j]) next
      if(.pheno_iou_boxes(z[i,],z[j,])>=iou_threshold) suppressed[j] <- TRUE
    }
  }
  z <- z[keep,,drop=FALSE]; z$object_id <- seq_len(nrow(z))
  pheno_detection(z,engine="merged",provenance=list(iou_threshold=iou_threshold,class_aware=class_aware))
}

#' Detection metrics using greedy IoU matching
#'
#' @param truth Ground-truth detections.
#' @param prediction Predicted detections.
#' @param iou_threshold Matching threshold.
#' @param class_aware Require equal classes.
#' @return List with summary and matched-pair table.
#' @export
#' @examples
#' truth <- pheno_detection(data.frame(class="leaf",confidence=1,xmin=0,ymin=0,xmax=10,ymax=10))
#' pred <- pheno_detection(data.frame(class="leaf",confidence=.9,xmin=1,ymin=1,xmax=10,ymax=10))
#' pheno_detection_metrics(truth,pred)
#' pheno_detection_metrics(truth,pred,iou_threshold=.75)$summary
pheno_detection_metrics <- function(truth,prediction,iou_threshold=.5,class_aware=TRUE) {
  t <- if(inherits(truth,"pheno_detection")) as.data.frame(truth$data) else as.data.frame(truth)
  p <- if(inherits(prediction,"pheno_detection")) as.data.frame(prediction$data) else as.data.frame(prediction)
  used <- rep(FALSE,nrow(t)); matches<-list()
  if(nrow(p)) for(i in order(p$confidence,decreasing=TRUE)){
    candidates <- which(!used); if(class_aware) candidates<-candidates[t$class[candidates]==p$class[i]]
    if(!length(candidates)) next
    ios <- vapply(candidates,function(j).pheno_iou_boxes(t[j,],p[i,]),numeric(1)); k<-which.max(ios)
    if(length(k)&&ios[k]>=iou_threshold){j<-candidates[k];used[j]<-TRUE;matches[[length(matches)+1L]]<-data.frame(truth_id=t$object_id[j] %||% j,pred_id=p$object_id[i] %||% i,class=p$class[i],iou=ios[k])}
  }
  tp<-length(matches);fp<-nrow(p)-tp;fn<-nrow(t)-tp;precision<-if(tp+fp)tp/(tp+fp) else NA_real_;recall<-if(tp+fn)tp/(tp+fn) else NA_real_;f1<-if(is.finite(precision)&&is.finite(recall)&&precision+recall>0)2*precision*recall/(precision+recall)else NA_real_
  mtab<-if(length(matches))tibble::as_tibble(do.call(rbind,matches)) else tibble::tibble(truth_id=integer(),pred_id=integer(),class=character(),iou=numeric())
  list(summary=tibble::tibble(tp=tp,fp=fp,fn=fn,precision=precision,recall=recall,f1=f1,mean_iou=if(nrow(mtab))mean(mtab$iou)else NA_real_,count_bias=nrow(p)-nrow(t)), matches=mtab)
}

#' Counting error metrics
#' @param truth Numeric true counts.
#' @param prediction Numeric predicted counts.
#' @return One-row tibble.
#' @export
#' @examples
#' pheno_count_metrics(c(10,12,9),c(11,11,8))
#' pheno_count_metrics(20,18)
#' pheno_count_metrics(c(0,5,10), c(1,5,9))
pheno_count_metrics <- function(truth,prediction) {
  truth<-as.numeric(truth);prediction<-as.numeric(prediction);if(length(truth)!=length(prediction))stop("truth and prediction lengths differ.",call.=FALSE);ok<-is.finite(truth)&is.finite(prediction);truth<-truth[ok];prediction<-prediction[ok];if(!length(truth))return(tibble::tibble(n=0L,bias=NA_real_,mae=NA_real_,rmse=NA_real_,relative_error=NA_real_,correlation=NA_real_))
  e<-prediction-truth;rel<-abs(e[truth!=0]/truth[truth!=0]);corv<-if(length(e)>1L&&stats::sd(truth)>0&&stats::sd(prediction)>0)stats::cor(truth,prediction)else NA_real_;tibble::tibble(n=length(e),bias=mean(e),mae=mean(abs(e)),rmse=sqrt(mean(e^2)),relative_error=if(length(rel))mean(rel)else NA_real_,correlation=corv)
}

#' Derived-trait agreement metrics
#' @param truth True quantitative trait.
#' @param prediction Estimated trait.
#' @return One-row tibble with bias, MAE, RMSE, relative bias, correlation, and CCC.
#' @export
#' @examples
#' pheno_trait_metrics(c(10,20,30),c(11,19,29))
#' pheno_trait_metrics(100,95)
#' pheno_trait_metrics(c(5,10,15,20), c(5.5,9.5,14,21))
pheno_trait_metrics <- function(truth,prediction) {
  truth<-as.numeric(truth);prediction<-as.numeric(prediction);if(length(truth)!=length(prediction))stop("truth and prediction lengths differ.",call.=FALSE);ok<-is.finite(truth)&is.finite(prediction);truth<-truth[ok];prediction<-prediction[ok];if(!length(truth))return(tibble::tibble(n=0L,bias=NA_real_,mae=NA_real_,rmse=NA_real_,relative_bias=NA_real_,correlation=NA_real_,ccc=NA_real_))
  e<-prediction-truth; mt<-mean(truth); mp<-mean(prediction); vt<-if(length(truth)>1L)stats::var(truth)else NA_real_; vp<-if(length(truth)>1L)stats::var(prediction)else NA_real_; cv<-if(length(truth)>1L)stats::cov(truth,prediction)else NA_real_;den<-vt+vp+(mt-mp)^2;corv<-if(length(truth)>1L&&stats::sd(truth)>0&&stats::sd(prediction)>0)stats::cor(truth,prediction)else NA_real_;ccc<-if(length(truth)>1L&&is.finite(den)&&den>0)2*cv/den else NA_real_
  tibble::tibble(n=length(e),bias=mean(e),mae=mean(abs(e)),rmse=sqrt(mean(e^2)),relative_bias=if(abs(mt)>.pheno_eps)mean(e)/mt else NA_real_,correlation=corv,ccc=ccc)
}
