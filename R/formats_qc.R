# Annotation formats and QC ------------------------------------------------

#' Export detections to YOLO label format
#'
#' @param detections `pheno_detection` or compatible table.
#' @param image_width Image width.
#' @param image_height Image height.
#' @param class_map Named integer vector or character class order.
#' @param path Optional output text file.
#' @return Character YOLO lines invisibly if written, visibly otherwise.
#' @export
#' @examples
#' d<-pheno_detection(data.frame(class="leaf",confidence=.9,xmin=10,ymin=20,xmax=50,ymax=60))
#' pheno_to_yolo(d,100,100,class_map="leaf")
#' pheno_to_yolo(d,100,100,class_map=c(leaf=0L))
#' f<-tempfile();pheno_to_yolo(d,100,100,class_map="leaf",path=f);unlink(f)
pheno_to_yolo <- function(detections,image_width,image_height,class_map=NULL,path=NULL){z<-if(inherits(detections,"pheno_detection"))as.data.frame(detections$data)else as.data.frame(detections);if(!is.finite(image_width)||!is.finite(image_height)||image_width<=0||image_height<=0)stop("image_width and image_height must be positive.",call.=FALSE);if(is.null(class_map)){classes<-sort(unique(z$class));id<-match(z$class,classes)-1L}else if(is.character(class_map)&&is.null(names(class_map))){id<-match(z$class,class_map)-1L}else if(!is.null(names(class_map))){id<-suppressWarnings(as.integer(class_map[match(z$class,names(class_map))]))}else stop("class_map must be a character class order or a named integer mapping.",call.=FALSE);if(anyNA(id)||any(id<0L))stop("class_map does not contain valid non-negative ids for all classes.",call.=FALSE);cx<-(z$xmin+z$xmax)/2/image_width;cy<-(z$ymin+z$ymax)/2/image_height;w<-(z$xmax-z$xmin)/image_width;h<-(z$ymax-z$ymin)/image_height;if(any(!is.finite(c(cx,cy,w,h)))||any(w<0)||any(h<0))stop("Invalid detection geometry for YOLO export.",call.=FALSE);lines<-sprintf("%d %.8f %.8f %.8f %.8f",id,cx,cy,w,h);if(is.null(path))return(lines);writeLines(lines,path,useBytes=TRUE);invisible(lines)}

#' Import YOLO bounding-box labels
#' @param path Label text file or character lines.
#' @param image_width Image width.
#' @param image_height Image height.
#' @param class_map Character class order; first entry is class 0.
#' @param image_id Optional image identifier.
#' @return `pheno_detection`.
#' @export
#' @examples
#' lines<-"0 0.5 0.5 0.4 0.2"
#' pheno_from_yolo(lines,100,100,"leaf")
#' f<-tempfile();writeLines(lines,f);pheno_from_yolo(f,100,100,"leaf");unlink(f)
pheno_from_yolo <- function(path,image_width,image_height,class_map,image_id=NULL){lines<-if(length(path)==1L&&file.exists(path))readLines(path,warn=FALSE)else as.character(path);if(!length(lines))return(pheno_detection(data.frame(class=character(),confidence=numeric(),xmin=numeric(),ymin=numeric(),xmax=numeric(),ymax=numeric()),image_id=image_id,engine="yolo_format"));parts<-strsplit(trimws(lines),"[[:space:]]+");m<-do.call(rbind,lapply(parts,function(z)as.numeric(z[1:5])));cls<-m[,1]+1L;if(any(cls<1|cls>length(class_map)))stop("YOLO class id outside class_map.",call.=FALSE);cx<-m[,2]*image_width;cy<-m[,3]*image_height;w<-m[,4]*image_width;h<-m[,5]*image_height;tab<-data.frame(class=class_map[cls],confidence=1,xmin=cx-w/2,ymin=cy-h/2,xmax=cx+w/2,ymax=cy+h/2);pheno_detection(tab,image_size=c(image_height,image_width),image_id=image_id,engine="yolo_format")}

#' Export detections to a COCO-style object
#' @param detections `pheno_detection` or table.
#' @param image_id Integer image id.
#' @param image_width Image width.
#' @param image_height Image height.
#' @param categories Optional class vector.
#' @param file Optional JSON file; requires `jsonlite`.
#' @return COCO-style list.
#' @export
#' @references
#' Lin TY et al. (2014). Microsoft COCO: Common Objects in Context. ECCV 2014.
#' \doi{10.1007/978-3-319-10602-1_48}.
#' @examples
#' d<-pheno_detection(data.frame(class="leaf",confidence=.9,xmin=10,ymin=20,xmax=50,ymax=60))
#' pheno_to_coco(d,1,100,100)
#' names(pheno_to_coco(d,1,100,100))
pheno_to_coco <- function(detections,image_id=1L,image_width,image_height,categories=NULL,file=NULL){z<-if(inherits(detections,"pheno_detection"))as.data.frame(detections$data)else as.data.frame(detections);categories<-categories %||% sort(unique(z$class));cid<-match(z$class,categories);anns<-lapply(seq_len(nrow(z)),function(i)list(id=i,image_id=as.integer(image_id),category_id=cid[i],bbox=c(z$xmin[i],z$ymin[i],z$xmax[i]-z$xmin[i],z$ymax[i]-z$ymin[i]),area=(z$xmax[i]-z$xmin[i])*(z$ymax[i]-z$ymin[i]),iscrowd=0,score=z$confidence[i]));out<-list(images=list(list(id=as.integer(image_id),width=image_width,height=image_height)),categories=lapply(seq_along(categories),function(i)list(id=i,name=categories[i])),annotations=anns);if(!is.null(file)){if(!.pheno_pkg_available("jsonlite"))stop("jsonlite is required to write COCO JSON.",call.=FALSE);jsonlite::write_json(out,file,auto_unbox=TRUE,pretty=TRUE)};out}

#' Import a COCO-style detection object
#' @param x COCO list or JSON file.
#' @param image_id Optional selected image id.
#' @return `pheno_detection` or named list for multiple images.
#' @export
#' @examples
#' d<-pheno_detection(data.frame(class="leaf",confidence=.9,xmin=10,ymin=20,xmax=50,ymax=60))
#' co<-pheno_to_coco(d,1,100,100);pheno_from_coco(co)
#' pheno_from_coco(co,image_id=1)
pheno_from_coco <- function(x,image_id=NULL){if(is.character(x)&&length(x)==1L&&file.exists(x)){if(!.pheno_pkg_available("jsonlite"))stop("jsonlite is required to read COCO JSON.",call.=FALSE);x<-jsonlite::read_json(x,simplifyVector=FALSE)};if(is.null(x$categories)||is.null(x$images)||is.null(x$annotations))stop("COCO object must contain images, categories, and annotations.",call.=FALSE);cats<-stats::setNames(vapply(x$categories,function(z)as.character(z$name),character(1)),vapply(x$categories,function(z)as.character(z$id),character(1)));ids<-if(is.null(image_id))vapply(x$images,function(im)as.integer(im$id),integer(1))else as.integer(image_id);make<-function(id){im<-Filter(function(z)as.integer(z$id)==id,x$images);size<-if(length(im))c(height=as.numeric(im[[1]]$height %||% NA_real_),width=as.numeric(im[[1]]$width %||% NA_real_))else NULL;a<-Filter(function(z)as.integer(z$image_id)==id,x$annotations);if(!length(a))return(pheno_detection(data.frame(class=character(),confidence=numeric(),xmin=numeric(),ymin=numeric(),xmax=numeric(),ymax=numeric()),image_id=as.character(id),image_size=size,engine="coco"));tab<-do.call(rbind,lapply(a,function(z){bb<-as.numeric(unlist(z$bbox));if(length(bb)<4L)stop("COCO bbox must contain x, y, width, height.",call.=FALSE);cl<-cats[[as.character(z$category_id)]];if(is.null(cl))stop("COCO annotation references an unknown category_id.",call.=FALSE);data.frame(class=cl,confidence=as.numeric(z$score %||% 1),xmin=bb[1],ymin=bb[2],xmax=bb[1]+bb[3],ymax=bb[2]+bb[4])}));pheno_detection(tab,image_id=as.character(id),image_size=size,engine="coco")};out<-lapply(ids,make);names(out)<-as.character(ids);if(length(out)==1L)out[[1]]else out}

#' Quality control for object/instance annotations
#' @param x `pheno_detection`, `pheno_instances`, or detection table.
#' @param image_width Optional width.
#' @param image_height Optional height.
#' @param min_area Minimum box/mask area.
#' @param duplicate_iou IoU threshold for duplicate-box flags.
#' @return A tibble of issues; empty means no detected issue.
#' @export
#' @examples
#' d<-pheno_detection(data.frame(class="leaf",confidence=.9,xmin=-1,ymin=0,xmax=5,ymax=5))
#' pheno_annotation_qc(d,image_width=10,image_height=10)
#' pheno_annotation_qc(pheno_instances(list(matrix(TRUE,5,5))))
pheno_annotation_qc <- function(x,image_width=NULL,image_height=NULL,min_area=1,duplicate_iou=.95){issues<-list();add<-function(id,type,detail)issues[[length(issues)+1L]]<<-data.frame(object_id=id,issue=type,detail=detail,stringsAsFactors=FALSE);if(inherits(x,"pheno_instances")){for(i in seq_along(x$masks)){a<-sum(x$masks[[i]]);if(a<min_area)add(i,"tiny_or_empty_mask",paste("area",a))};z<-as.data.frame(x$data)}else z<-if(inherits(x,"pheno_detection"))as.data.frame(x$data)else as.data.frame(x);if(nrow(z)){for(i in seq_len(nrow(z))){id<-z$object_id[i] %||% i;a<-(z$xmax[i]-z$xmin[i])*(z$ymax[i]-z$ymin[i]);if(a<min_area)add(id,"tiny_or_invalid_box",paste("area",a));if(!is.null(image_width)&&(z$xmin[i]<0||z$xmax[i]>image_width))add(id,"x_out_of_bounds","box exceeds image width");if(!is.null(image_height)&&(z$ymin[i]<0||z$ymax[i]>image_height))add(id,"y_out_of_bounds","box exceeds image height")};if(nrow(z)>1)for(i in 1:(nrow(z)-1))for(j in (i+1):nrow(z))if(z$class[i]==z$class[j]&&.pheno_iou_boxes(z[i,],z[j,])>=duplicate_iou)add(z$object_id[j] %||% j,"possible_duplicate",paste("overlaps object",z$object_id[i] %||% i))};if(!length(issues))return(tibble::tibble(object_id=integer(),issue=character(),detail=character()));tibble::as_tibble(do.call(rbind,issues))}
