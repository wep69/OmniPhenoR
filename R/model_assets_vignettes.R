# Model cache, explicit downloads, and precompiled vignette helpers --------

#' List known pretrained-model integration templates
#'
#' OmniPhenoR does not bundle third-party model weights. The registry records
#' integration templates and licensing cautions; `available = FALSE` means that
#' the user must provide/obtain weights under appropriate terms.
#' @return A tibble.
#' @export
#' @examples
#' pheno_pretrained_models()
#' subset(pheno_pretrained_models(), task == "object_detection")
#' subset(pheno_pretrained_models(), backend == "ultralytics_yolo")
pheno_pretrained_models <- function(){tibble::tibble(model_id=c("user_yolo_detection","user_yolo_segmentation","leafmachine2_models","external_maskrcnn"),task=c("object_detection","instance_segmentation","herbarium_phenotyping","instance_segmentation"),backend=c("ultralytics_yolo","ultralytics_yolo","leafmachine2","maskrcnn_external"),bundled=FALSE,available=FALSE,license=c("AGPL-3.0 or Enterprise; user responsibility","AGPL-3.0 or Enterprise; user responsibility","GPL-3.0 repository plus model-specific terms","model-specific"),note=c("No weights are distributed by OmniPhenoR.","No weights are distributed by OmniPhenoR.","Use an explicit external LeafMachine2 installation.","Register an external adapter/model."))}

#' Get or create the model-cache directory
#' @param path Optional cache path.
#' @param create Create the directory explicitly.
#' @return Normalized path.
#' @export
#' @examples
#' pheno_model_cache(create=FALSE)
#' d<-file.path(tempdir(),"omniphenor-models")
#' pheno_model_cache(d,create=TRUE);unlink(d,recursive=TRUE)
#' pheno_model_cache(file.path(tempdir(), "read-only-example"), create = FALSE)
pheno_model_cache <- function(path=NULL,create=FALSE){path<-path %||% getOption("OmniPhenoR.model_cache",file.path(tools::R_user_dir("OmniPhenoR","cache"),"models"));if(create&&!dir.exists(path))dir.create(path,recursive=TRUE,showWarnings=FALSE);normalizePath(path,winslash="/",mustWork=FALSE)}

#' Explicitly download a model or auxiliary file
#'
#' This helper is never called during package load, examples, vignettes, or
#' checks. The caller must explicitly request the download and, when a license
#' notice is supplied, explicitly acknowledge it.
#'
#' @param url Source URL.
#' @param destfile Destination path.
#' @param sha256 Optional expected SHA-256.
#' @param license Optional license notice.
#' @param accept_license Explicit acknowledgement when `license` is supplied.
#' @param overwrite Replace existing file.
#' @return Destination path invisibly.
#' @export
#' @examples
#' # Network operation deliberately not run in examples.
#' if (FALSE) pheno_model_download("https://example.org/model.bin", tempfile(),
#'   accept_license = TRUE)
#' if (FALSE) pheno_model_download("https://example.org/model.bin", tempfile(),
#'   sha256 = "expected_hash")
#' if (FALSE) pheno_model_download("https://example.org/model.bin", tempfile(),
#'   license = "model license", accept_license = TRUE)
pheno_model_download <- function(url,destfile,sha256=NULL,license=NULL,accept_license=FALSE,overwrite=FALSE){if(!is.null(license)&&!isTRUE(accept_license))stop("Read the supplied license notice and set accept_license = TRUE explicitly before download.",call.=FALSE);if(file.exists(destfile)&&!overwrite)stop("destfile exists; set overwrite = TRUE.",call.=FALSE);dir.create(dirname(destfile),recursive=TRUE,showWarnings=FALSE);utils::download.file(url,destfile,mode="wb",quiet=FALSE);if(!is.null(sha256)){got<-digest::digest(destfile,file=TRUE,algo="sha256");if(!identical(tolower(got),tolower(sha256))){unlink(destfile);stop("SHA-256 verification failed; downloaded file was removed.",call.=FALSE)}};invisible(normalizePath(destfile,winslash="/",mustWork=TRUE))}

#' List installed/precompiled package vignettes
#' @param pattern Optional regular expression for vignette id/title/topic.
#' @return Vignette artifact registry.
#' @export
#' @examples
#' pheno_vignettes()
#' pheno_vignettes("YOLO|Python")
#' pheno_vignettes("object|instance")
pheno_vignettes <- function(pattern=NULL){f<-system.file("metadata","vignette_artifacts.csv",package="OmniPhenoR");if(!nzchar(f)||!file.exists(f)){f<-file.path("inst","metadata","vignette_artifacts.csv");if(!file.exists(f))return(tibble::tibble())};z<-utils::read.csv(f,stringsAsFactors=FALSE,check.names=FALSE);if(!is.null(pattern)){keep<-grepl(pattern,paste(z$artifact_id,z$title,z$backend,z$notes),ignore.case=TRUE);z<-z[keep,,drop=FALSE]};tibble::as_tibble(z)}

#' Load a compact frozen vignette result
#' @param id Artifact identifier or filename stem.
#' @return R object/data frame depending on stored extension.
#' @export
#' @examples
#' pheno_example_result("mock_yolo_leaf_detection")
#' head(pheno_example_result("cross_engine_demo"))
#' head(pheno_example_result("instance_demo"))
pheno_example_result <- function(id){base<-system.file("extdata","vignette-results",package="OmniPhenoR");if(!nzchar(base))base<-file.path("inst","extdata","vignette-results");candidates<-file.path(base,paste0(id,c(".rds",".csv",".tsv",".json",".txt")));hit<-candidates[file.exists(candidates)];if(!length(hit))stop("Unknown frozen vignette result: ",id,call.=FALSE);f<-hit[1];if(grepl("[.]rds$",f,ignore.case=TRUE))readRDS(f)else if(grepl("[.]csv$",f,ignore.case=TRUE))utils::read.csv(f,stringsAsFactors=FALSE,check.names=FALSE)else if(grepl("[.]tsv$",f,ignore.case=TRUE))utils::read.delim(f,stringsAsFactors=FALSE,check.names=FALSE)else if(grepl("[.]json$",f,ignore.case=TRUE)){if(!requireNamespace("jsonlite",quietly=TRUE))stop("Optional package 'jsonlite' is required for JSON vignette fixtures.",call.=FALSE);jsonlite::fromJSON(f,simplifyVector=TRUE)}else readLines(f,warn=FALSE)}
