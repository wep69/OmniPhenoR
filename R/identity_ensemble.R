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
#'
#' Mask inputs may be logical masks, numeric matrices, or `pheno_prediction`
#' objects. A numeric matrix with values in \[0, 1\] is read as a foreground
#' probability map and contributes that probability as a soft vote (a 0/1
#' matrix is therefore an ordinary mask vote); values outside \[0, 1\] or
#' `NA` are errors rather than being thresholded silently. A
#' `pheno_prediction` with a probability matrix, or an `H x W x 2`
#' probability array (second channel = foreground, the package convention),
#' likewise contributes its probability; without probabilities its mask is
#' the vote. `H x W x C` probability arrays with `C > 2` are averaged over
#' models and the consensus is the per-pixel argmax class, with exact
#' argmax ties returned as `NA` (and warned about) instead of silently
#' picking the first class.
#'
#' A pixel whose mean vote/probability is exactly `threshold` is a tie.
#' Ties do **not** become positive silently: by default (`ties =
#' "negative"`) they are negative, `ties = "positive"` restores the old
#' `>= threshold` rule, and `ties = "error"` stops. Whenever ties occur
#' under the first two policies a warning reports how many, and the count
#' and policy are recorded in the result provenance.
#'
#' One declared exception: `threshold = 1` means unanimity is required
#' **and sufficient**. A pixel with mean vote/probability exactly 1 (every
#' input votes foreground, or probability 1 throughout) is positive under
#' every `ties` policy, is not counted as a tie, and does not trigger the
#' tie warning or the `ties = "error"` stop; any mean below 1 is
#' negative. Without this exception unanimity could never be positive,
#' since no mean can exceed 1.
#'
#' @param ... Predictions/detections.
#' @param threshold Mean vote/probability required for consensus; a single
#'   number in (0, 1]. A pixel must exceed it, subject to `ties`, except
#'   that `threshold = 1` is met exactly by unanimity (see Details).
#' @param iou_threshold IoU threshold for detection merging; a single number
#'   in \[0, 1\].
#' @param ties Policy for pixels exactly at `threshold`: `"negative"`
#'   (default), `"positive"`, or `"error"`.
#' @return Consensus prediction or merged detections.
#' @export
#' @examples
#' m<-pheno_data("leaf_mask"); pheno_ensemble(m,m,threshold=.5)
#' d<-pheno_detection(data.frame(class="leaf",confidence=.9,xmin=1,ymin=1,xmax=5,ymax=5));
#'     pheno_ensemble(d,d)
#' pheno_ensemble(pheno_prediction(m), pheno_prediction(m), threshold = .75)
pheno_ensemble <- function(..., threshold = .5, iou_threshold = .5,
                           ties = c("negative", "positive", "error")) {
  ties <- match.arg(ties)
  if (!is.numeric(threshold) || length(threshold) != 1L ||
      !is.finite(threshold) || threshold <= 0 || threshold > 1) {
    stop("threshold must be a single number in (0, 1].", call. = FALSE)
  }
  if (!is.numeric(iou_threshold) || length(iou_threshold) != 1L ||
      !is.finite(iou_threshold) || iou_threshold < 0 || iou_threshold > 1) {
    stop("iou_threshold must be a single number in [0, 1].", call. = FALSE)
  }
  xs <- list(...)
  if (!length(xs)) stop("Supply predictions.", call. = FALSE)
  is_detection <- vapply(xs, inherits, logical(1), "pheno_detection")
  if (all(is_detection)) {
    return(do.call(pheno_merge_detections,
                   c(xs, list(iou_threshold = iou_threshold))))
  }
  if (any(is_detection)) {
    stop("Cannot ensemble detections with masks/probabilities; ",
         "supply only pheno_detection objects or only masks/predictions.",
         call. = FALSE)
  }

  tol <- 1e-12
  check_prob_map <- function(z, what) {
    if (!is.numeric(z) && !is.logical(z)) {
      stop(what, " must be a logical mask or numeric probabilities in [0, 1].",
           call. = FALSE)
    }
    if (anyNA(z)) stop(what, " must not contain NA.", call. = FALSE)
    if (is.numeric(z) && (any(z < -tol) || any(z > 1 + tol))) {
      stop(what, " values must lie in [0, 1] to be read as probabilities; ",
           "convert class-label masks to logical first.", call. = FALSE)
    }
    pmin(pmax(as.numeric(z), 0), 1)
  }

  # Normalise each input to either a binary score matrix (vote/probability
  # of foreground) or a multiclass probability array.
  inputs <- lapply(seq_along(xs), function(i) {
    z <- xs[[i]]
    what <- paste0("ensemble input ", i)
    classes <- NULL
    if (inherits(z, "pheno_prediction")) {
      classes <- z$classes
      prob <- z$probability
      if (!is.null(prob) && is.array(prob) && length(dim(prob)) == 3L) {
        if (dim(prob)[3] == 2L) {
          score <- matrix(check_prob_map(prob[, , 2], what),
                          nrow = dim(prob)[1], ncol = dim(prob)[2])
          return(list(kind = "binary", score = score, classes = classes,
                      input_type = "probability_array_2class"))
        }
        vals <- check_prob_map(prob, what)
        arr <- array(vals, dim = dim(prob), dimnames = dimnames(prob))
        sums <- apply(arr, c(1, 2), sum)
        if (any(abs(sums - 1) > 1e-5)) {
          stop(what, " probabilities must sum to 1 over classes per pixel.",
               call. = FALSE)
        }
        return(list(kind = "multiclass", score = arr, classes = classes,
                    input_type = "probability_array_multiclass"))
      }
      if (!is.null(prob) && is.matrix(prob)) {
        score <- matrix(check_prob_map(prob, what),
                        nrow = nrow(prob), ncol = ncol(prob),
                        dimnames = dimnames(prob))
        return(list(kind = "binary", score = score, classes = classes,
                    input_type = "probability_matrix"))
      }
      if (is.null(z$mask) || !is.matrix(z$mask)) {
        stop(what, " is a pheno_prediction without a mask or probability ",
             "map; classification predictions cannot be ensembled as masks.",
             call. = FALSE)
      }
      z <- z$mask
      what <- paste0(what, " mask")
    }
    if (is.array(z) && length(dim(z)) == 3L) {
      # Bare probability array, same reading as for pheno_prediction.
      if (dim(z)[3] == 2L) {
        score <- matrix(check_prob_map(z[, , 2], what),
                        nrow = dim(z)[1], ncol = dim(z)[2])
        return(list(kind = "binary", score = score, classes = classes,
                    input_type = "probability_array_2class"))
      }
      vals <- check_prob_map(z, what)
      arr <- array(vals, dim = dim(z), dimnames = dimnames(z))
      sums <- apply(arr, c(1, 2), sum)
      if (any(abs(sums - 1) > 1e-5)) {
        stop(what, " probabilities must sum to 1 over classes per pixel.",
             call. = FALSE)
      }
      return(list(kind = "multiclass", score = arr, classes = classes,
                  input_type = "probability_array_multiclass"))
    }
    if (!is.matrix(z)) {
      stop(what, " must be a mask/probability matrix, an H x W x C ",
           "probability array, or a pheno_prediction.", call. = FALSE)
    }
    score <- matrix(check_prob_map(z, what), nrow = nrow(z), ncol = ncol(z),
                    dimnames = dimnames(z))
    list(kind = "binary", score = score, classes = classes,
         input_type = if (is.logical(z)) "mask" else "probability_matrix")
  })

  kinds <- vapply(inputs, function(z) z$kind, character(1))
  if (length(unique(kinds)) > 1L) {
    stop("Cannot ensemble binary masks/probabilities with multiclass ",
         "probability arrays.", call. = FALSE)
  }
  dims <- lapply(inputs, function(z) dim(z$score))
  if (length(unique(vapply(dims, function(z) paste(z, collapse = "x"),
                           character(1)))) > 1L) {
    stop("Mask dimensions differ.", call. = FALSE)
  }
  class_sets <- Filter(Negate(is.null), lapply(inputs, function(z) z$classes))
  classes <- if (length(class_sets)) class_sets[[1]] else NULL
  if (length(class_sets) > 1L &&
      any(!vapply(class_sets, function(z) identical(z, classes), logical(1)))) {
    stop("Ensemble inputs have different classes.", call. = FALSE)
  }
  input_types <- vapply(inputs, function(z) z$input_type, character(1))
  mean_score <- Reduce(`+`, lapply(inputs, function(z) z$score)) / length(inputs)

  if (kinds[1] == "multiclass") {
    d <- dim(mean_score)
    if (!is.null(classes) && length(classes) != d[3]) {
      stop("classes must match the number of probability channels.",
           call. = FALSE)
    }
    flat <- matrix(mean_score, nrow = d[1] * d[2], ncol = d[3])
    top <- apply(flat, 1, max)
    n_top <- rowSums(abs(flat - top) <= tol)
    cons <- max.col(flat, ties.method = "first")
    n_ties <- sum(n_top > 1L)
    if (n_ties > 0L) {
      if (ties == "error") {
        stop(n_ties, " pixel(s) tie between classes in the ensemble ",
             "argmax (ties = \"error\").", call. = FALSE)
      }
      warning(n_ties, " pixel(s) tie between classes in the ensemble ",
              "argmax; returned as NA instead of silently picking the ",
              "first class.", call. = FALSE)
      cons[n_top > 1L] <- NA_integer_
    }
    cons <- matrix(as.integer(cons), nrow = d[1], ncol = d[2])
    return(pheno_prediction(
      cons, probability = mean_score, classes = classes,
      engine = "ensemble",
      provenance = list(n_models = length(inputs), threshold = threshold,
                        ties = ties, n_ties = n_ties,
                        tie_fraction = n_ties / length(cons),
                        input_types = input_types,
                        score = "mean class probability; consensus = argmax")))
  }

  # Declared exception at threshold = 1: unanimity (mean exactly 1) is
  # positive under every ties policy and is not a tie; nothing can exceed
  # 1, so the strict ">" rule would make unanimity negative.
  unanimous <- threshold >= 1 - tol & mean_score >= 1 - tol
  is_tie <- abs(mean_score - threshold) <= tol & !unanimous
  n_ties <- sum(is_tie)
  if (n_ties > 0L && ties == "error") {
    stop(n_ties, " pixel(s) have mean vote/probability exactly at ",
         "threshold = ", format(threshold), " (ties = \"error\").",
         call. = FALSE)
  }
  cons <- if (ties == "positive") mean_score >= threshold - tol else
    mean_score > threshold + tol
  cons <- cons | unanimous
  if (n_ties > 0L) {
    warning(n_ties, " pixel(s) tie exactly at threshold = ",
            format(threshold), "; counted as ",
            if (ties == "positive") "positive" else "negative",
            " (ties = \"", ties, "\"), not silently as positive.",
            call. = FALSE)
  }
  pheno_prediction(
    cons, probability = mean_score, classes = classes,
    threshold = threshold, engine = "ensemble",
    provenance = list(n_models = length(inputs), threshold = threshold,
                      ties = ties, n_ties = n_ties,
                      tie_fraction = n_ties / length(cons),
                      input_types = input_types,
                      score = "mean vote/probability"))
}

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
