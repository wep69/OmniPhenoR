# Biological identity, aggregation, and cross-engine validation ------------

#' Construct explicit biological identity records
#' @param image_id Unique image identifiers.
#' @param study_id Study identifier.
#' @param environment_id Optional environment identifiers.
#' @param plot_id Optional plot identifiers.
#' @param plant_id Optional plant identifiers.
#' @param organ_id Optional organ identifiers.
#' @return Identity tibble.
#' @export
#' @examples
#' pheno_identity(c("i1","i2"),"study1",plot_id=c("p1","p2"),plant_id=c("a","b"))
#' pheno_identity("i1","study1",environment_id="field")
#' pheno_identity(c("i1","i2"), "trial", environment_id = "E1", organ_id = c("leaf1","leaf2"))
pheno_identity <- function(image_id,study_id,environment_id=NULL,plot_id=NULL,plant_id=NULL,organ_id=NULL){n<-length(image_id);repn<-function(x)if(is.null(x))rep(NA_character_,n)else if(length(x)==1L)rep(as.character(x),n)else{if(length(x)!=n)stop("Identity fields must have length 1 or match image_id.",call.=FALSE);as.character(x)};if(anyDuplicated(image_id))stop("image_id must be unique.",call.=FALSE);tibble::tibble(study_id=repn(study_id),environment_id=repn(environment_id),plot_id=repn(plot_id),plant_id=repn(plant_id),organ_id=repn(organ_id),image_id=as.character(image_id))}

#' Link detected objects to experimental identity
#' @param objects `pheno_detection`, `pheno_instances`, or data frame.
#' @param identity Identity table.
#' @param by Join field, normally `image_id`.
#' @return Joined tibble.
#' @export
#' @examples
#' d<-pheno_detection(data.frame(class="leaf",confidence=.9,xmin=1,ymin=1,xmax=5,ymax=5),
#'   image_id="i1")
#' id<-pheno_identity("i1","study",plant_id="plant1")
#' pheno_link_objects(d,id)
pheno_link_objects <- function(objects,identity,by="image_id"){z<-if(inherits(objects,"pheno_detection")||inherits(objects,"pheno_instances"))as.data.frame(objects$data)else as.data.frame(objects);if((inherits(objects,"pheno_detection")||inherits(objects,"pheno_instances"))&&by=="image_id"&&!by%in%names(z))z[[by]]<-objects$image_id;if(!by%in%names(z)||!by%in%names(identity))stop("Join field missing.",call.=FALSE);if(anyDuplicated(identity[[by]]))stop("identity join field must be unique to prevent accidental row multiplication.",call.=FALSE);tibble::as_tibble(merge(z,identity,by=by,all.x=TRUE,sort=FALSE))}

#' Aggregate object-level traits to biological units
#' @param data Data frame or canonical object result.
#' @param by Grouping columns.
#' @param traits Numeric traits; defaults to all numeric columns except obvious identifiers.
#' @param functions Summary functions among `mean`, `median`, `sum`, `sd`, `min`, `max`.
#' @return Wide summary tibble including object count.
#' @export
#' @examples
#' z<-data.frame(plant_id=c("a","a","b"),area=c(10,12,20),severity=c(2,4,5))
#' pheno_aggregate_traits(z,"plant_id")
#' pheno_aggregate_traits(z,"plant_id",traits="area",functions=c("mean","sum"))
#' pheno_aggregate_traits(transform(z, severity = NA_real_), "plant_id", traits = "severity")
pheno_aggregate_traits <- function(data,by,traits=NULL,functions=c("mean","median","sum","sd")){z<-if(inherits(data,"pheno_detection")||inherits(data,"pheno_instances"))as.data.frame(data$data)else as.data.frame(data);if(!all(by%in%names(z)))stop("Grouping columns not found.",call.=FALSE);if(!nrow(z))return(tibble::as_tibble(z[FALSE,by,drop=FALSE]));if(is.null(traits))traits<-setdiff(names(z)[vapply(z,is.numeric,logical(1))],c("object_id"));if(any(!traits%in%names(z)))stop("Trait columns not found.",call.=FALSE);allowed<-c("mean","median","sum","sd","min","max");if(any(!functions%in%allowed))stop("Unsupported summary function.",call.=FALSE);summarise_one<-function(v,fn){ok<-is.finite(v);if(!any(ok))return(NA_real_);v<-v[ok];switch(fn,mean=mean(v),median=stats::median(v),sum=sum(v),sd=if(length(v)>1L)stats::sd(v)else NA_real_,min=min(v),max=max(v))};key<-interaction(z[by],drop=TRUE,lex.order=TRUE);idx<-split(seq_len(nrow(z)),key);rows<-lapply(idx,function(ii){base<-z[ii[1],by,drop=FALSE];base$n_objects<-length(ii);for(tr in traits)for(fn in functions)base[[paste0(tr,"_",fn)]]<-summarise_one(as.numeric(z[[tr]][ii]),fn);base});tibble::as_tibble(do.call(rbind,rows))}

#' Ensemble masks or object detections
#' @param ... Predictions/detections.
#' @param threshold Fraction of mask votes required for consensus.
#' @param iou_threshold IoU threshold for detection merging.
#' @return Consensus prediction or merged detections.
#' @export
#' @examples
#' m<-pheno_data("leaf_mask"); pheno_ensemble(m,m,threshold=.5)
#' d<-pheno_detection(data.frame(class="leaf",confidence=.9,xmin=1,ymin=1,xmax=5,ymax=5));
#'     pheno_ensemble(d,d)
#' pheno_ensemble(pheno_prediction(m), pheno_prediction(m), threshold = .75)
pheno_ensemble <- function(...,threshold=.5,iou_threshold=.5){xs<-list(...);if(!length(xs))stop("Supply predictions.",call.=FALSE);if(all(vapply(xs,inherits,logical(1),"pheno_detection")))return(do.call(pheno_merge_detections,c(xs,list(iou_threshold=iou_threshold))));masks<-lapply(xs,function(z){if(inherits(z,"pheno_prediction"))z$mask else as.matrix(z)!=0});dims<-lapply(masks,dim);if(length(unique(vapply(dims,function(z) paste(z,collapse="x"),character(1))))>1)stop("Mask dimensions differ.",call.=FALSE);vote<-Reduce(`+`,lapply(masks,as.numeric));dim(vote)<-dims[[1]];cons<-vote/length(masks)>=threshold;pheno_prediction(cons,probability=vote/length(masks),engine="ensemble",provenance=list(n_models=length(masks),threshold=threshold))}

#' Cross-engine validation against ground truth
#' @param truth Ground truth.
#' @param ... Named engine predictions.
#' @param type `segmentation` or `detection`.
#' @param iou_threshold Detection matching IoU.
#' @return Tidy comparison table.
#' @export
#' @examples
#' m<-pheno_data("leaf_mask"); pheno_cross_engine_validate(m,native=m,other=m,type="segmentation")
#' d<-pheno_detection(data.frame(class="leaf",confidence=1,xmin=0,ymin=0,xmax=5,ymax=5)); 
#'     pheno_cross_engine_validate(d,a=d,b=d,type="detection")
#' pheno_cross_engine_validate(m, classical=m, consensus=m, type="segmentation")
pheno_cross_engine_validate <- function(truth,...,type=c("segmentation","detection"),iou_threshold=.5){type<-match.arg(type);xs<-list(...);if(!length(xs))stop("Supply predictions.",call.=FALSE);if(is.null(names(xs))||any(!nzchar(names(xs))))names(xs)<-paste0("engine",seq_along(xs));rows<-lapply(seq_along(xs),function(i){if(type=="segmentation"){z<-pheno_segmentation_metrics(truth,xs[[i]]);z$engine<-names(xs)[i];z}else{z<-pheno_detection_metrics(truth,xs[[i]],iou_threshold=iou_threshold)$summary;z$engine<-names(xs)[i];z}});out<-do.call(rbind,rows);out[,c("engine",setdiff(names(out),"engine")),drop=FALSE]}

#' Compare model performance summaries
#' @param metrics Named list of one-row metric tables.
#' @param benchmark Optional benchmark table from `pheno_benchmark()`.
#' @return Combined comparison table/list.
#' @export
#' @examples
#' pheno_compare_models(list(a=data.frame(dice=.9),b=data.frame(dice=.85)))
#' pheno_compare_models(list(a=data.frame(iou=.8),b=data.frame(iou=.7)),
#'   benchmark=data.frame(method=c("a","b"),elapsed_sec=c(.1,.2)))
#' pheno_compare_models(list(native=data.frame(mae=.1), external=data.frame(mae=.12)))
pheno_compare_models <- function(metrics,benchmark=NULL){if(!is.list(metrics)||!length(metrics))stop("metrics must be a named list.",call.=FALSE);if(is.null(names(metrics)))names(metrics)<-paste0("model",seq_along(metrics));rows<-lapply(seq_along(metrics),function(i){z<-as.data.frame(metrics[[i]]);if(nrow(z)!=1L)stop("Each metric entry must have one row.",call.=FALSE);z$model<-names(metrics)[i];z});tab<-do.call(rbind,rows);tab<-tab[,c("model",setdiff(names(tab),"model")),drop=FALSE];if(is.null(benchmark))return(tibble::as_tibble(tab));list(metrics=tibble::as_tibble(tab),benchmark=tibble::as_tibble(benchmark))}
